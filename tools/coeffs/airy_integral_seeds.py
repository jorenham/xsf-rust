"""Print the grid and Taylor seed tables for `airy_integrals` (src/xsf/airy/integrals.rs).

Usage (from the repository root):

    uv run --project tools tools/coeffs/airy_integral_seeds.py | rustfmt --emit stdout
"""

from flint import arb, ctx

FIRST_ANCHOR = 2.0
CELL_WIDTH = 0.5
END = 20.0


def integrals(x: arb) -> tuple[arb, arb]:
    """Integrals of Ai and Bi from zero to x by integrating DLMF 9.4.1-9.4.3."""
    third = arb(1) / 3
    c1 = 1 / (arb(9).root(3) * (2 * third).gamma())
    c2 = 1 / (arb(3).root(3) * third.gamma())
    z = x**3 / 9
    f = c1 * x * z.hypgeom([third], [2 * third, 4 * third])
    g = c2 * x**2 / 2 * z.hypgeom([2 * third], [4 * third, 5 * third])
    return f - g, arb(3).sqrt() * (f + g)


def bi_neg_anchor(left: float, right: float) -> float:
    """Choose an anchor where the oscillating Bi integral is small on the cell."""
    lo, hi = (integrals(-arb(x))[1] for x in (left, right))
    if (lo < 0) != (hi < 0):
        while (mid := (left + right) / 2) not in (left, right):
            value = integrals(-arb(mid))[1]
            if (value < 0) == (lo < 0):
                left, lo = mid, value
            else:
                right, hi = mid, value
    return left if abs(lo) < abs(hi) else right


def rounded(x: arb) -> float:
    """Certify rounding by checking that the entire ball rounds to one binary64 value."""
    result = float(x)
    assert float(x.lower()) == result == float(x.upper()), x
    return result


def f64(x: float) -> str:
    """Format the shortest round-tripping decimal as a Rust f64 literal."""
    r = repr(x)
    if "e" in r:
        m, e = r.split("e")
        return f"{m}e{int(e):+d}"
    return r


def main() -> None:
    ctx.prec = 320
    rows = int((END - FIRST_ANCHOR) / CELL_WIDTH)
    anchors = [FIRST_ANCHOR + i * CELL_WIDTH for i in range(rows)]
    bi_anchors = [bi_neg_anchor(a, a + CELL_WIDTH) for a in anchors]
    print("/// Left endpoint of the first Taylor cell.")
    print(f"pub(super) const FIRST_ANCHOR: f64 = {FIRST_ANCHOR};\n")
    print("/// Width of a Taylor cell.")
    print(f"const CELL_WIDTH: f64 = {CELL_WIDTH};\n")
    print(
        "/// Taylor seeds [integral, slope, curvature] at the left endpoints of the cells, with the"
    )
    print(
        "/// oscillating Bi integral expanded at `BI_NEG_ANCHORS`. Integrate Ai(t), Bi(t), Ai(-t), Bi(-t)"
    )
    print(
        "/// from 0 to the anchor, in that order. The integrals use 1F2 in 320-bit Arb, and the slopes and"
    )
    print("/// curvatures use Arb's Airy functions and their derivatives. See")
    print("/// `tools/coeffs/airy_integral_seeds.py`.")
    print("#[rustfmt::skip]")
    print(f"const SEEDS: [[[f64; 3]; 4]; {rows}] = [")
    low = []
    for left, bi_anchor in zip(anchors, bi_anchors, strict=True):
        a = arb(left)
        b = -arb(bi_anchor)
        ap, bp = integrals(a)
        an = integrals(-a)[0]
        bn = integrals(b)[1]
        ai, dai, bi, dbi = a.airy()
        nai, dnai, _, _ = (-a).airy()
        _, _, nbi, dnbi = b.airy()
        low_row = []
        seed_row = []
        for f, y, dy in (
            (ap, ai, dai),
            (bp, bi, dbi),
            (-an, nai, -dnai),
            (-bn, nbi, -dnbi),
        ):
            hi = rounded(f)
            low_row.append(f64(rounded(f - hi)))
            seed_row.append(f"[{f64(hi)}, {f64(rounded(y))}, {f64(rounded(dy))}]")
        print(f"    [{', '.join(seed_row)}],")
        low.append(", ".join(low_row))
    print("];\n")
    print(
        "/// Low parts of the integrals in SEEDS, rounded from Arb after subtracting their"
    )
    print("/// binary64 high parts.")
    print("#[rustfmt::skip]")
    print("const INTEGRAL_LO: [[f64; 4]; SEEDS.len()] = [")
    for row in low:
        print(f"    [{row}],")
    print("];")
    print(
        "\n/// Anchors of the oscillating Bi integral, chosen within each cell to reduce cancellation."
    )
    print(
        "/// A zero of the integral where the cell has one, else the endpoint where it is smaller."
    )
    print("const BI_NEG_ANCHORS: [f64; SEEDS.len()] = [")
    for a in bi_anchors:
        print(f"    {f64(a)},")
    print("];")


if __name__ == "__main__":
    main()
