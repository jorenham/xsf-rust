"""Print the coefficients for src/ext/logint.rs using Arb."""

import sys
from collections.abc import Callable
from pathlib import Path

from flint import arb, ctx

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "accuracy"))

from specs import _arb_riemann_r


def rounded(x: arb) -> float:
    assert float(x.lower()) == float(x.upper())
    return float(x)


def emit(name: str, values: list[arb]) -> None:
    print("\n#[rustfmt::skip]")
    print(f"const {name}: [f64; {len(values)}] = [")
    terms = [str(rounded(v)) for v in reversed(values)]
    if name == "AT_TWO":
        # (exp(a) - 1) / a at a = log(2).
        terms[-1] = "LOG2_E"
    for i in range(0, len(terms), 3):
        print("    " + ", ".join(terms[i : i + 3]) + ",")
    print("];")


def taylor(a: arb) -> list[arb]:
    # (a + h) d/dh [Ei(a + h) - log(a + h)] = exp(a + h) - 1.
    term = a.exp()
    d = (term - 1) / a
    result = [d]
    for k in range(1, 17):
        term /= k
        d = (term - d) / a
        result.append(d / (k + 1))
    return result


def chebyshev(f: Callable[[arb], arb], n: int) -> list[arb]:
    angles = [arb(2 * j + 1) / (2 * n) for j in range(n)]
    values = [f((a.cos_pi() + 1) / 2) for a in angles]
    return [
        sum((v * (k * a).cos_pi() for v, a in zip(values, angles)), arb(0)) * 2 / n
        for k in range(n)
    ]


def small_r(u: arb) -> arb:
    t = 12 * (2 ** (6 * u) - 1)
    x = (-t).exp()
    with ctx.workprec(192):
        scale = 24 + t * (12 + t * (3 + t))
        return (scale * _arb_riemann_r(x) - 24) * (1 + t) / t


def large_r(u: arb) -> arb:
    t = 16 * (2 ** (3 * u) - 1)
    x = t.exp()
    return ((1 + t) * _arb_riemann_r(x) / x - 1) * (1 + t) / t


def small_li(u: arb) -> arb:
    t = -(2 ** (7 * u - 1))
    return (t - 0.5) * t.ei() / t.exp()


if __name__ == "__main__":
    ctx.prec = 256
    a = arb(0.37)
    for _ in range(6):
        a = (a - a.ei() * a / a.exp()).mid()
    root = arb(a, arb(2) ** -200)
    assert root.lower().ei() < 0 < root.upper().ei()
    mu = root.exp()
    print(rounded(mu), rounded(mu - rounded(mu)), rounded(root), rounded(arb(2).li()))
    emit("AT_MU", taylor(root))
    emit("AT_TWO", taylor(arb(2).log()))
    emit("SMALL_LI", chebyshev(small_li, 30))
    emit("LARGE_R", chebyshev(large_r, 44))
    ctx.prec = 1408
    emit("SMALL_R", chebyshev(small_r, 72))
