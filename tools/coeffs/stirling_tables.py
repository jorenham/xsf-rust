"""Print the Stirling correction tables in src/xsf/cephes/gamma.rs.

uv run --project tools tools/coeffs/stirling_tables.py
"""

from decimal import Decimal

import mpmath as mp


def rust_literal(v: float) -> str:
    """The shortest round-trip digits, with an exponent below 1e-6 as in gamma.rs."""
    s = repr(v)
    if "e" not in s:
        return s
    mantissa, exponent = s.split("e")
    if int(exponent) >= -6:
        return format(Decimal(s), "f")
    return f"{mantissa}e{int(exponent)}"


def scaled_correction(u: mp.mpf) -> mp.mpf:
    x = 3 / (1 + u) - 1
    return mp.re(
        x * (mp.loggamma(x) - (x - 0.5) * mp.log(x) + x - mp.log(2 * mp.pi) / 2)
    )


def main() -> None:
    with mp.workdps(70):
        coeffs: list[mp.mpf] = mp.chebyfit(scaled_correction, [-1, 1], 28)  # pyrefly: ignore[missing-attribute]
        for name, terms in (("ODD", coeffs[::2]), ("EVEN", coeffs[1::2])):
            print("    #[rustfmt::skip]")
            print(f"    const {name}: [f64; {len(terms)}] = [")
            for a, b in zip(terms[::2], terms[1::2], strict=True):
                print(f"        {rust_literal(float(a))}, {rust_literal(float(b))},")
            print("    ];")


if __name__ == "__main__":
    main()
