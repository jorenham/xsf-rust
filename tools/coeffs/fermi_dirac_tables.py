"""Print ETA2, BREAKS, and COEFFICIENTS for src/xsf/fermi_dirac.rs.

Usage (from the repository root):

    uv run --project tools tools/coeffs/fermi_dirac_tables.py

Interpolate F_{-1/2} at first-kind Chebyshev nodes with 420-bit Arb. Integrate twice
in powers of x - anchor, fixing both integration constants by the polylogarithm at the anchor.
"""

from collections.abc import Iterator
from itertools import pairwise

from flint import arb, arb_poly, ctx


def coefficients(left: int, right: int, n: int) -> list[arb]:
    radius = arb(right - left) / 2
    mid = left + radius
    anchor = left + radius / 4
    nodes = [mid + radius * (arb(2 * k + 1) / (2 * n)).cos_pi() for k in range(n)]
    poly = arb_poly.interpolate(
        [x - anchor for x in nodes], [-(-x.exp()).polylog(0.5) for x in nodes]
    )
    z = -anchor.exp()
    half = poly.integral() - z.polylog(1.5)
    return (half.integral() - z.polylog(2.5)).coeffs()


def format_values(values: list[arb]) -> Iterator[str]:
    for x in values:
        assert float(x.lower()) == float(x.upper()), x
        mantissa, _, exponent = repr(float(x)).partition("e")
        whole, dot, digits = mantissa.partition(".")
        fraction = "_".join(digits[i : i + 3] for i in range(0, len(digits), 3))
        power = f"e{int(exponent)}" if exponent else ""
        yield f"{whole}{dot}{fraction}{power}"


if __name__ == "__main__":
    ctx.prec = 420
    # Separating even terms in zeta(s) gives 2*eta(s) = 2*(1 - 2^(1-s))*zeta(s), s = 2k.
    eta2 = [2 * (1 - arb(2) ** (1 - s)) * arb(s).zeta() for s in range(2, 21, 2)]
    print(f"        const ETA2: [f64; {len(eta2)}] = [")
    for value in format_values(eta2):
        print(f"            {value},")
    print("        ];")

    breaks = (-2, 0, 3, 8, 20, 48)
    node_counts = (21, 28, 26, 27, 26)
    breaks_literal = ", ".join(f"{x:.1f}" for x in breaks)
    print(f"const BREAKS: [f64; {len(breaks)}] = [{breaks_literal}];")
    print("#[rustfmt::skip]")
    print(f"const COEFFICIENTS: [&[f64]; {len(node_counts)}] = [")
    for (left, right), n in zip(pairwise(breaks), node_counts, strict=True):
        row = ", ".join(format_values(coefficients(left, right, n)))
        print(f"    &[{row}],")
    print("];")
