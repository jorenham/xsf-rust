"""Print the five polynomial tables and the Sommerfeld factors ETA2 in src/xsf/fermi_dirac.rs.

Usage (from the repository root):

    uv run --project tools tools/fermi_dirac_tables.py

Interpolate F_{-1/2} at first-kind Chebyshev nodes with 420-bit Arb. Integrate twice
in powers of x - anchor, fixing both integration constants by the polylogarithm at the anchor.
"""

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


def table(name: str, values: list[arb], indent: str = "") -> None:
    print(f"{indent}const {name}: [f64; {len(values)}] = [")
    for x in values:
        assert float(x.lower()) == float(x.upper()), x
        mantissa, _, exponent = repr(float(x)).partition("e")
        whole, dot, digits = mantissa.partition(".")
        fraction = "_".join(digits[i : i + 3] for i in range(0, len(digits), 3))
        power = f"e{int(exponent)}" if exponent else ""
        print(f"{indent}    {whole}{dot}{fraction}{power},")
    print(f"{indent}];")


if __name__ == "__main__":
    ctx.prec = 420
    # Separating even terms in zeta(s) gives 2*eta(s) = 2*(1 - 2^(1-s))*zeta(s), s = 2k.
    eta2 = [2 * (1 - arb(2) ** (1 - s)) * arb(s).zeta() for s in range(2, 21, 2)]
    table("ETA2", eta2, "        ")
    for name, left, right, n in (
        ("NEG2_TO_0", -2, 0, 21),
        ("ZERO_TO_3", 0, 3, 28),
        ("THREE_TO_8", 3, 8, 26),
        ("EIGHT_TO_20", 8, 20, 27),
        ("TWENTY_TO_48", 20, 48, 26),
    ):
        table(name, coefficients(left, right, n))
