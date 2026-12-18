"""List the rows of docs/accuracy.md whose xsf-rust errors lean to one sign.

Usage (from the repository root; or `just bias`):

    uv run --project tools tools/accuracy/bias.py [--only NAME,...] [--missing]

For each domain of `specs.py` (or of `--only`, by spec or function name) with cached references
(see `accuracy.py`), evaluate xsf-rust on the report inputs and take the signed relative errors
e = (f - ref) / ref, of the real and imaginary parts apart for complex rows, with the magnitude of
the report's error for scaled rows. Over the core samples, those with 1 < |e| / eps < `BAD_EPS`
(eps of the row type), compute n, the sign balance 2 P(e > 0) - 1, the two-sided sign-test
p-value and the mean e. Print a markdown table of the row parts with |balance| >= `BALANCE_MIN`,
n >= `N_MIN` and p < `P_MAX`, by p, and the number (with `--missing`, the list) of domains
skipped without cached references. The cache is only read.
"""

import argparse
import cmath
import math
import sys
from fractions import Fraction
from typing import Final, NamedTuple

import fuzz_diff
import mpmath as mp
from binary32 import F32_EPS, nearest_f32

import accuracy

BALANCE_MIN: Final = 0.8
N_MIN: Final = 100
P_MAX: Final = 1e-6


class Part(NamedTuple):
    row: str  # spec name, with the part of a complex row
    domain: str
    n: int
    balance: float
    p: Fraction  # exact, since it underflows f64 for large unanimous samples
    mean: float


def signed_error(y: complex, ref: accuracy.Ref, f32: bool = False) -> complex | None:
    """The signed relative error of `y`, scaled down as in `accuracy.error` for a scaled row;
    None for a non-finite `y`, or a zero or non-finite reference."""
    value, scale = ref
    assert not isinstance(scale, list)
    if isinstance(value, list):
        r = mp.mpc(*value)
    else:
        assert isinstance(value, str)
        r = mp.mpf(nearest_f32(value)) if f32 else mp.mpf(value)
    if not (cmath.isfinite(y) and mp.isfinite(r)) or r == 0:
        return None
    e = (y - r) / r
    if scale is not None:
        e *= min(1, abs(r) / mp.mpf(scale))
    return complex(e)


def sign_test(k: int, n: int) -> Fraction:
    """The two-sided binomial sign-test p-value of `k` positive signs out of `n` (exact)."""
    k = min(k, n - k)
    term, tail = 1, 0
    for i in range(k + 1):
        tail += term
        term = term * (n - i) // (i + 1)
    return min(Fraction(1), Fraction(2 * tail, 2**n))


def summarize(row: str, domain: str, errs: list[float]) -> Part:
    pos = sum(e > 0 for e in errs)
    n = len(errs)
    mean = math.fsum(errs) / n if n else math.nan
    return Part(row, domain, n, 2 * pos / n - 1 if n else 0.0, sign_test(pos, n), mean)


def parts(
    job: accuracy.Job, ys: list[complex], refs: list[accuracy.Ref | str]
) -> list[Part]:
    """The core-sample statistics of a domain, per part of a complex row."""
    spec = job.spec
    eps = F32_EPS if spec.f32 else sys.float_info.epsilon
    errs = [
        e
        for y, r in zip(ys, refs, strict=True)
        if isinstance(r, list) and (e := signed_error(y, r, spec.f32)) is not None
    ]
    domain = spec.domains[job.di].desc(spec.args)

    def core(part: list[float]) -> list[float]:
        return [e for e in part if eps < abs(e) < accuracy.BAD_EPS * eps]

    re = core([e.real for e in errs])
    if not spec.complex:
        return [summarize(spec.name, domain, re)]
    return [
        summarize(f"{spec.name} Re", domain, re),
        summarize(f"{spec.name} Im", domain, core([e.imag for e in errs])),
    ]


def flagged(found: list[Part]) -> list[Part]:
    """The row parts with a significant lean to one sign, by p-value."""
    keep = [
        p
        for p in found
        if abs(p.balance) >= BALANCE_MIN and p.n >= N_MIN and p.p < P_MAX
    ]
    return sorted(keep, key=lambda p: p.p)


def table(found: list[Part]) -> str:
    lines = ["| row | domain | n | balance | mean e |", "|---|---|--:|--:|--:|"]
    lines += [
        f"| {p.row} | {p.domain.replace('|', '\\|')} | {p.n} | {p.balance:+.2f} | {p.mean:+.1e} |"
        for p in found
    ]
    return "\n".join(lines)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    ap.add_argument("--only", default="", help="comma-separated spec or function names")
    ap.add_argument("--missing", action="store_true", help="list the skipped domains")
    opts = ap.parse_args()
    cmd = [*accuracy.build_rust(), "xsf"]
    found: list[Part] = []
    missing: list[str] = []
    for spec in fuzz_diff.select(ap, list(filter(None, opts.only.split(",")))):
        cached: list[tuple[accuracy.Job, list[accuracy.Ref | str]]] = []
        for di, dom in enumerate(spec.domains):
            job = accuracy.make_job(spec, di)
            if (rr := accuracy.cached_refs(job)) is None:
                missing.append(f"{spec.name} [{dom.desc(spec.args)}]")
            else:
                cached.append((job, rr))
        if cached:
            ys = iter(accuracy.run(cmd, accuracy.calls([job for job, _ in cached])))
            for job, rr in cached:
                found += parts(job, [next(ys) for _ in job.args], rr)
    flags = flagged(found)
    print(table(flags))
    print(f"\n{len(flags)} of {len(found)} row parts flagged; ", end="")
    print(f"{len(missing)} domains skipped without cached references")
    if opts.missing:
        for m in missing:
            print(f"- {m}")


if __name__ == "__main__":
    main()
