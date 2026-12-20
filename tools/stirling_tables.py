"""Print the Stirling correction tables in src/xsf/cephes/gamma.rs.

uv run --project tools tools/stirling_tables.py
"""

import mpmath as mp


def scaled_correction(u: mp.mpf) -> mp.mpf:
    x = 3 / (1 + u) - 1
    return mp.re(
        x * (mp.loggamma(x) - (x - 0.5) * mp.log(x) + x - mp.log(2 * mp.pi) / 2)
    )


with mp.workdps(70):
    coeffs = mp.chebyfit(scaled_correction, [-1, 1], 28)  # pyrefly: ignore[missing-attribute]
    for name, terms in (("ODD", coeffs[::2]), ("EVEN", coeffs[1::2])):
        print(f"const {name}: [f64; {len(terms)}] = [")
        for a, b in zip(terms[::2], terms[1::2], strict=True):
            print(f"    {float(a)}, {float(b)},")
        print("];")
