"""Print the quadrature rules and the Mills ratio table of `owens_t` and `bivariate_normal_cdf`.

Usage (from the repository root):

    uv run --project tools tools/coeffs/bvn_tables.py

- `T5_8` (src/xsf/cephes/owens_t.rs): the positive half of the 16-point Gauss-Legendre rule on
  [-1, 1], with the nodes squared and the weights divided by 2 pi.
- `LEGENDRE_32`, `LEGENDRE_24`, `TILT_11`, `TILT_18`, `LAG_16`, `MILLS`
  (src/xsf/multivariate_normal.rs): Gauss-Legendre rules on [0, 1], Gaussian rules for the weight
  exp(-c t - t^2/2) on [0, inf) with c = 9/4 and 5/2, the Gauss-Laguerre rule, and the Mills ratio
  interpolated at 18 Chebyshev roots per interval, its constant split into two words.

The rules come from the eigenvalues of the Jacobi matrix at 100 decimal digits (Golub-Welsch). The
tilted rules get its entries from the moments M_0 = mills(c), M_1 = 1 - c M_0,
M_(j+1) = j M_(j-1) - c M_j with Chebyshev's algorithm. The Mills ratio uses 400-bit Arb.
"""

from collections.abc import Iterator
from fractions import Fraction

import mpmath as mp
from flint import arb, arb_poly, ctx

type Rule = list[tuple[mp.mpf, mp.mpf]]


def real(x: mp.mpf | mp.mpc) -> mp.mpf:
    assert isinstance(x, mp.mpf), x
    return x


def golub_welsch(a: list[mp.mpf], b: list[mp.mpf], mu0: mp.mpf) -> Rule:
    """The Gaussian rule of the monic recurrence p_(k+1) = (x - a_k) p_k - b_k p_(k-1)"""
    n = len(a)
    jacobi = mp.diag(a)
    for k in range(n - 1):
        jacobi[k, k + 1] = jacobi[k + 1, k] = real(mp.sqrt(b[k + 1]))
    x, v = mp.eigsy(jacobi)
    return sorted((real(x[i]), mu0 * real(v[0, i]) ** 2) for i in range(n))


def legendre(n: int, left: int) -> Rule:
    """Gauss-Legendre on [left, 1] for left = -1 or 0"""
    half = mp.mpf(1 - left) / 2
    b = [mp.mpf(0)] + [half**2 * k**2 / (4 * k**2 - 1) for k in range(1, n)]
    return golub_welsch([1 - half] * n, b, 2 * half)


def laguerre(n: int) -> Rule:
    a = [mp.mpf(2 * k + 1) for k in range(n)]
    return golub_welsch(a, [mp.mpf(k**2) for k in range(n)], mp.mpf(1))


def tilted(n: int, c: mp.mpf) -> Rule:
    """The Gaussian rule for exp(-c t - t^2/2) on [0, inf), from Chebyshev's algorithm"""
    mu = [mp.ncdf(-c) / mp.npdf(c)]
    mu.append(1 - c * mu[0])
    while len(mu) < 2 * n:
        mu.append((len(mu) - 1) * mu[-2] - c * mu[-1])
    a, b = [mu[1] / mu[0]], [mu[0]]
    prev, sigma = [mp.mpf(0)] * (2 * n), mu
    for k in range(1, n):
        row = [mp.mpf(0)] * (2 * n)
        for j in range(k, 2 * n - k):
            row[j] = sigma[j + 1] - a[k - 1] * sigma[j] - b[k - 1] * prev[j]
        a.append(row[k + 1] / row[k] - sigma[k] / sigma[k - 1])
        b.append(row[k] / sigma[k - 1])
        prev, sigma = sigma, row
    return golub_welsch(a, b, mu[0])


def mills(x: arb) -> arb:
    return (x / arb(2).sqrt()).erfc() * (x * x / 2).exp() * (arb.pi() / 2).sqrt()


def mills_row(center: Fraction, radius: Fraction, n: int = 18) -> list[float]:
    """Center, low part of the constant, then the coefficients in u = x - center, descending"""
    nodes = [exact(radius) * (arb(2 * k + 1) / (2 * n)).cos_pi() for k in range(n)]
    poly = arb_poly.interpolate(nodes, [mills(exact(center) + u) for u in nodes])
    coeffs = [to_float(x) for x in poly.coeffs()]
    low = to_float(poly.coeffs()[0] - coeffs[0])
    return [float(center), low, *reversed(coeffs)]


def exact(q: Fraction) -> arb:
    return arb(q.numerator) / q.denominator


def to_float(x: arb) -> float:
    assert float(x.lower()) == float(x.upper()), x
    return float(x)


def print_rule(name: str, rule: list[tuple[float, float]]) -> None:
    print(f"const {name}: [(f64, f64); {len(rule)}] = [")
    for x, w in rule:
        print(f"    ({x!r}, {w!r}),")
    print("];")


def mills_intervals() -> Iterator[tuple[Fraction, Fraction]]:
    """Width 1/2 on [-1, 1], then doubling at x = 1, 3, 7, 15, 31 up to 63"""
    for i in range(4):
        yield Fraction(2 * i - 3, 4), Fraction(1, 4)
    for e in range(5):
        for i in (1, 3):
            yield Fraction(2 ** (e + 1) - 1) + Fraction(i * 2**e, 2), Fraction(2**e, 2)


if __name__ == "__main__":
    mp.mp.dps = 100
    ctx.prec = 400
    t5 = [(x * x, w / (2 * mp.pi)) for x, w in legendre(16, -1) if x > 0]
    print_rule("T5_8", [(float(x), float(w)) for x, w in t5])
    for n in (32, 24):
        print_rule(f"LEGENDRE_{n}", [(float(x), float(w)) for x, w in legendre(n, 0)])
    for n, c in ((11, mp.mpf(9) / 4), (18, mp.mpf(5) / 2)):
        print_rule(f"TILT_{n}", [(float(x), float(w)) for x, w in tilted(n, c)])
    print_rule("LAG_16", [(float(x), float(w)) for x, w in laguerre(16)])
    rows = [mills_row(center, radius) for center, radius in mills_intervals()]
    print("#[rustfmt::skip]")
    print(f"const MILLS: [[f64; 20]; {len(rows)}] = [")
    for row in rows:
        print("    [")
        for i in range(0, len(row), 3):
            print("        " + " ".join(f"{x!r}," for x in row[i : i + 3]))
        print("    ],")
    print("];")
