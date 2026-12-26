"""Print the terms of `whittaker_wave` (src/xsf/specfun/whittaker_large_kappa.rs) and their bounds.

Usage (from the repository root):

    uv run --project tools tools/coeffs/whittaker_phase.py

In ln(x), W = M_{κ,μ}(x) / sqrt(x) solves W'' + f W = 0 with f = κx - x^2/4 - μ^2 (DLMF 13.14.1). So
W = C cos(p) / sqrt(p') with p'^2 = f + sqrt(p') (1/sqrt(p'))''. Its solution by orders of
derivatives is p = p_0 + p_1 + ..., p_0' = sqrt(f). For G = p'^2 and L = G'/G, the last term of p'^2
is L^2/16 - L'/4, which gives G and p' by recurrence.

With v = x/κ and q = (μ/κ)^2, κ only scales f by κ^2 and p_i by κ^(1 - 2i), so κ = 1 here:

    p_i' = sqrt(f) g_i / f^(3i),    p_i = n_i / ((1 - q)^(2i - 1) f^(3i - 3/2))

with polynomials g_i, n_i in v and q. Such a p_i has no additive constant: like the phase of
J_(2μ)(2 sqrt(κx)), to which p tends for small x/κ (DLMF 13.8.9, 10.17.3), it is odd in sqrt(f).

All is exact, except for the bounds, which are maxima on a grid.
"""

from collections.abc import Callable

import numpy as np
from flint import Ordering, fmpq, fmpq_mpoly, fmpq_mpoly_ctx
from numpy.polynomial.polynomial import polyval2d

RING: fmpq_mpoly_ctx = fmpq_mpoly_ctx.get(["v", "q"], Ordering.lex)
V: fmpq_mpoly = RING.gen(0)
Q: fmpq_mpoly = RING.gen(1)
F = V - V**2 / 4 - Q
DF: fmpq_mpoly = F.derivative(0)  # d/dv, so that V * DF is f'
ZERO: fmpq_mpoly = RING.constant(0)
ONE: fmpq_mpoly = RING.constant(1)

type Array = np.ndarray[tuple[int, int], np.dtype[np.float64]]
type Terms = dict[tuple[int, ...], fmpq]


def derivative(p: fmpq_mpoly, k: int) -> fmpq_mpoly:
    """The numerator of (p / f^k)' = ... / f^(k + 1)."""
    return V * (p.derivative(0) * F - p * DF * k)


def phase_derivatives(n: int) -> list[fmpq_mpoly]:
    """The g_i for i <= n."""
    # G and L are the sums of G_i / f^(3i - 1) and L_i / f^(3i + 1)
    big_g, big_l, g = [ONE], [V * DF], [ONE]
    for i in range(1, n + 1):
        square = sum((big_l[j] * big_l[i - 1 - j] for j in range(i)), ZERO)
        big_g.append(square / 16 - derivative(big_l[i - 1], 3 * i - 2) / 4)
        g.append((big_g[i] - sum((g[j] * g[i - j] for j in range(1, i)), ZERO)) / 2)
        lower = sum((big_l[j] * big_g[i - j] for j in range(i)), ZERO)
        big_l.append(derivative(big_g[i], 3 * i - 1) - lower)
    return g


def integrate(g: fmpq_mpoly, i: int) -> fmpq_mpoly:
    """The n_i of g_i."""
    # b / f^(k + 1/2) is left to integrate over v. As 1 - q = f + (df/dv)^2, integration by parts
    # lowers k down to 0, with a factor 1 - q each.
    b, n = g / V, ZERO
    steps = 3 * i - 1
    for k in range(steps, 0, -1):
        n = n * (1 - Q) - b * DF * F ** (steps - k) / fmpq(2 * k - 1, 2)
        b += (b * DF).derivative(0) / fmpq(2 * k - 1, 2)
    # the top term of d(v^k sqrt(f))/dv is that of -(k + 1)/4 v^(k + 1) / sqrt(f)
    while b != 0:
        k = b.degrees()[0] - 1
        top = (c * Q**j for (i, j), c in b.to_dict().items() if i == k + 1)
        a = sum(top, ZERO) * V**k * fmpq(-4, k + 1)
        b -= a.derivative(0) * F + a * DF / 2
        n += a * F**steps
    return n / (1 - Q) ** i  # (exact)


def show(name: str, p: Terms, denominator: int) -> None:
    """Print p by powers of q, each with the highest power of v first."""
    print(f"{denominator} {name}")
    for j in sorted({j for _, j in p}):
        row = {i: str(c * denominator) for (i, k), c in p.items() if k == j}
        print(f"  q^{j}:", *(row.get(i, "0") for i in range(max(row), -1, -1)))


def show_bound(name: str, p: Terms, scale: Callable[[Array, Array], Array]) -> None:
    """Print the largest |p| / scale(v, q) where f > 0."""
    grid = np.linspace(0, 1, 1002)[1:-1]
    v = 4 * grid[:, None] ** 2 + 0 * grid
    q = (v - v**2 / 4) * grid
    coeffs = np.zeros([1 + max(e) for e in zip(*p, strict=True)])
    for e, c in p.items():
        coeffs[e] = float(c)
    ratio = np.abs(polyval2d(v, q, coeffs)) / scale(v, q)
    print(f"  {np.max(ratio):.3f} {name}")


def main() -> None:
    g = phase_derivatives(4)
    g1, g2, g3, _ = (p.to_dict() for p in g[1:])
    n1, n2, n3, n4 = (integrate(p, i).to_dict() for i, p in enumerate(g[1:], 1))
    # what is left out of p_2 is of the order of q^2, and out of p_3 of v and q
    n2_rest: Terms = {(i, j): c for (i, j), c in n2.items() if j > 1 and i + j > 4}
    n3_rest: Terms = {(i, j): c for (i, j), c in n3.items() if i + j > 5}

    show("n_1", n1, 192)
    show("g_1", g1, 128)
    show("n_2", {e: c for e, c in n2.items() if e not in n2_rest}, 1474560)
    show("g_2", g2, 32768)
    show("n_3", {e: c for e, c in n3.items() if e not in n3_rest}, 10321920)

    print("Bounds of the rest, for d = v^2 / f^3:")
    show_bound("d^(3/2) q^2 / (1 - q)^3", n2_rest, lambda v, q: v**3 * q**2)
    show_bound(
        "d^(5/2) (v + 30 q) / (1 - q)^5", n3_rest, lambda v, q: v**5 * (v + 30 * q)
    )
    show_bound("d^(7/2) / (1 - q)^7", n4, lambda v, _: v**7)
    show_bound("d^3, of p' / sqrt(f)", g3, lambda v, _: v**6)


if __name__ == "__main__":
    main()
