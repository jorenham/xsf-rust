"""Print the table of src/ext/epstein_zeta.rs.

Usage (from the repository root):

    uv run --project tools tools/coeffs/epstein_zeta_table.py

`XI_RATIO`: the Taylor coefficients of ln(xi(1 + 2 v) / xi(1 - 2 v)) / v in v^2, the highest degree
first, with the Riemann xi function (DLMF 25.4.4). They decrease like 50^-k, as the zeros of xi are
at least 7.07 away from v = 0.
"""

from flint import acb, arb, arb_series, ctx

TERMS = 14


def main() -> None:
    ctx.prec = 256
    ctx.cap = 2 * TERMS
    v = arb_series([0, 1])
    # 2 v zeta(1 + 2 v) = 1 + 2 v (gamma_0 - 2 v gamma_1 + (2 v)^2 gamma_2 / 2! - ...)
    # (DLMF 25.2.4)
    zeta = [arb(1)]
    zeta += [
        -((arb(-2)) ** (k + 1)) * acb.stieltjes(k).real / arb(k).fac()
        for k in range(ctx.cap - 1)
    ]
    ln_xi = arb_series(zeta).log() + (v + 1.5).lgamma() - v * arb.pi().log()
    for c in reversed(ln_xi.coeffs()[1::2]):
        hi = float(2 * c)
        lo = float(2 * c - hi)
        print(f"    dd({hi}, {lo}),")


main()
