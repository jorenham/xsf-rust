"""Generate the root split and Taylor coefficients for expi in src/xsf/expint.rs."""

from flint import arb, ctx


def rounded(x: arb) -> float:
    assert float(x.lower()) == float(x.upper())
    return float(x)


def main() -> None:
    ctx.prec = 256
    x = arb(0.37)
    for _ in range(6):
        x = (x - x.ei() * x / x.exp()).mid()
    root = arb(x, arb(2) ** -200)
    assert root.lower().ei() < 0 < root.upper().ei()
    hi = rounded(root)
    print(hi, rounded(root - hi))

    # (root + h) Ei'(root + h) = exp(root) exp(h).
    a = arb(0)
    term = root.exp()
    coefficients: list[float] = []
    for k in range(1, 14):
        a = (term - a) / root
        coefficients.append(rounded(a / k))
        term /= k
    print(*reversed(coefficients), sep=",\n")


if __name__ == "__main__":
    main()
