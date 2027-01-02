"""Functions, domains, and high-precision mpmath references for the accuracy table.

Each `Spec` names an xsf-rust function (the same name is used by the Rust and C++ dump
programs), its argument names, a reference function, and one or more `Domain`s to sample.
The components of functions that return a tuple or an array are separate specs, e.g.
`fresnel.0` and `airy[2]`.

A reference function takes `mpf` arguments (the exact values of the f64 inputs) and returns
either the exact function value, or a `(value, scale)` tuple. With a scale, the error is
`min(|y - f| / |f|, |y - f| / scale)`; this is used for oscillatory functions, where the
relative error is meaningless near the zeros (see `NOTES`).

Where mpmath is known to be inaccurate or slow, the references use alternative formulas, e.g.
a direct Euler-Maclaurin sum for the Hurwitz zeta function, quadrature for `expn`, Arb for
`gammainc` and `gammaincc`, and a continued fraction for `betainc`. The references of
inverse functions find the root of the reference of the function itself (see `_invert`).
"""

import math
from bisect import bisect_right
from collections.abc import Callable, Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass, field, replace
from fractions import Fraction
from functools import cache, lru_cache, reduce
from itertools import accumulate, count, cycle, groupby, islice, product
from random import Random
from string import digits
from types import SimpleNamespace
from typing import (
    Any,
    ClassVar,
    Final,
    Protocol,
    Self,
    SupportsFloat,
    SupportsInt,
    TypedDict,
    Unpack,
    overload,
    override,
)

import flint
import gmpy2
import mpmath as mp
import numpy as np
from binary32 import F32_MAX, F32_TINY, as_f32
from mp_utils import DPS, require_mpf
from mpmath.ctx_mp import PrecisionManager
from mpmath.libmp import NoConvergence, dps_to_prec

DBL_MAX: Final = 1.7976931348623157e308

type Value = mp.mpf | mp.mpc
type Ref = Value | float | tuple[Value, mp.mpf | float]  # the value, or (value, scale)
type RealRef = mp.mpf | tuple[mp.mpf, mp.mpf]
# a reference of 1 to 7 arguments (each the exact value of an f64 input)
type RefFn = (
    Callable[[mp.mpf], Ref]
    | Callable[[mp.mpf, mp.mpf], Ref]
    | Callable[[mp.mpf, mp.mpf, mp.mpf], Ref]
    | Callable[[mp.mpf, mp.mpf, mp.mpf, mp.mpf], Ref]
    | Callable[[mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf], Ref]
    | Callable[[mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf], Ref]
    | Callable[[mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf, mp.mpf], Ref]
)
# a real function of 2 to 4 arguments
type _RealFn = (
    Callable[[mp.mpf, mp.mpf], mp.mpf]
    | Callable[[mp.mpf, mp.mpf, mp.mpf], mp.mpf]
    | Callable[[mp.mpf, mp.mpf, mp.mpf, mp.mpf], mp.mpf]
)
# an Arb function of 1 to 6 real balls
type _ArbFn[BallT: flint.arb | flint.acb] = (
    Callable[[flint.arb], BallT]
    | Callable[[flint.arb, flint.arb], BallT]
    | Callable[[flint.arb, flint.arb, flint.arb], BallT]
    | Callable[[flint.arb, flint.arb, flint.arb, flint.arb], BallT]
    | Callable[[flint.arb, flint.arb, flint.arb, flint.arb, flint.arb], BallT]
    | Callable[
        [flint.arb, flint.arb, flint.arb, flint.arb, flint.arb, flint.arb], BallT
    ]
)
# an Arb function of 1 to 4 complex balls
type _AcbFn = (
    Callable[[flint.acb], flint.acb]
    | Callable[[flint.acb, flint.acb], flint.acb]
    | Callable[[flint.acb, flint.acb, flint.acb], flint.acb]
    | Callable[[flint.acb, flint.acb, flint.acb, flint.acb], flint.acb]
)

# Unicode math for the table, escaped to keep the source ASCII
IN: Final = "\u2208"
MINUS: Final = "\u2212"
PM: Final = "\u00b1"
ELLIPSIS: Final = "\u2026"
SQRT: Final = "\u221a"
HALF: Final = "\u00bd"
MU: Final = "\u03bc"
SIGMA: Final = "\u03c3"
GAMMA: Final = "\u0393"
EPSILON: Final = "\u03b5"
PSI: Final = "\u03c8"
SUP: Final = str.maketrans(
    "-0123456789", "\u207b\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079"
)
COMPLEX_ARG_PAIRS: Final = {
    ("re", "im"): "z",
    ("xr", "xi"): "x",
    ("yr", "yi"): "y",
    ("zr", "zi"): "z",
    ("ur", "ui"): "u",
    ("pr", "pi"): "p",
    ("qr", "qi"): "q",
}
GREEK = {
    "phi": "\u03c6",
    "lambda": "\u03bb",
    "delta": "\u03b4",
    "sigma": "\u03c3",
    "gamma": "\u03b3",
    "theta": "\u03b8",
    "rho": "\u03c1",
    "eta": "\u03b7",
    "mu": "\u03bc",
    "kappa": "\u03ba",
    "nu": "\u03bd",
    "alpha": "\u03b1",
    "beta": "\u03b2",
    # (a_1, ..., a_9, b_1, ..., b_9 and x_1, ..., x_9, with subscript digits)
    **{f"{v}{k}": f"{v}{chr(0x2080 + k)}" for v in "abx" for k in range(1, 10)},
    **{
        arg: f"{part}\u00a0{var}"
        for (real, imag), var in COMPLEX_ARG_PAIRS.items()
        for arg, part in ((real, "Re"), (imag, "Im"))
    },
}


def nobreak(*parts: str) -> str:
    """Join the parts of one argument's domain with no-break spaces, and keep a leading sign
    attached to its interval, so that table cells only wrap between the arguments, or after
    a comma within the interval (the last part)."""
    *head, tail = (p.replace(" ", "\u00a0") for p in parts)
    s = "\u00a0".join([*head, tail.replace(",\u00a0", ", ")])
    return s.replace(f"{PM}[", f"{PM}\u2060[").replace(f"{MINUS}[", f"{MINUS}\u2060[")


def _var(argname: str) -> str:
    """The argument of a real or imaginary part, e.g. "z" for "re" (Re z), or "" if real."""
    name = GREEK.get(argname, argname)
    return name[3:] if name.startswith(("Re\u00a0", "Im\u00a0")) else ""


def _pretty_names(names: list[str]) -> str:
    """The names, with each run of four or more indexed arguments (a1, a2, ...) shortened to its
    first and last name around an ellipsis."""
    labels: list[str] = []
    for _, group in groupby(names, key=lambda a: a.rstrip(digits)):
        run = [GREEK.get(a, a) for a in group]
        labels += [run[0], ELLIPSIS, run[-1]] if len(run) > 3 else run
    return ", ".join(labels)


def wrap(s: str) -> str:
    """Put each argument's domain on its own line, i.e. break at the ", " between them (the ones
    outside brackets; within an argument's domain, `nobreak` leaves only those in intervals)."""
    parts: list[str] = []
    depth = start = 0
    for i, c in enumerate(s):
        if c in "([{":
            depth += 1
        elif c in ")]}":
            depth -= 1
        elif c == "," and depth == 0 and s[i + 1 : i + 2] == " ":
            parts.append(s[start:i])
            start = i + 2
    return "<br>".join([*parts, s[start:]])


class Dist(Protocol):
    """The distribution of one argument."""

    def sample(self, rng: Random) -> float: ...
    def desc(self) -> str: ...
    def pretty(self) -> str: ...


@dataclass(frozen=True)
class U:
    """Uniform on [lo, hi]."""

    lo: float
    hi: float

    def sample(self, rng: Random) -> float:
        return rng.uniform(self.lo, self.hi)

    def desc(self) -> str:
        return f"[{_g(self.lo)}, {_g(self.hi)}]"

    def pretty(self) -> str:
        if self.lo == self.hi:
            return f"{{{_u(self.lo)}}}"
        return f"[{_u(self.lo)}, {_u(self.hi)}]"


@dataclass(frozen=True)
class LU:
    """Log-uniform on [lo, hi] (0 < lo < hi), optionally with a random sign."""

    lo: float
    hi: float
    sign: int = 1  # 1, -1, or 0 for a random sign

    def sample(self, rng: Random) -> float:
        x = 10 ** rng.uniform(math.log10(self.lo), math.log10(self.hi))
        s = self.sign or rng.choice((-1, 1))
        return s * min(x, self.hi)

    def desc(self) -> str:
        pre = {1: "", -1: "-", 0: "+-"}[self.sign]
        return f"{pre}[{_g(self.lo)}, {_g(self.hi)}] (log)"

    def pretty(self) -> str:
        pre = {1: "", -1: MINUS, 0: PM}[self.sign]
        return f"{pre}[{_u(self.lo)}, {_u(self.hi)}]"


@dataclass(frozen=True)
class Int:
    """Uniform integer in [lo, hi]."""

    lo: int
    hi: int

    def sample(self, rng: Random) -> float:
        return float(rng.randint(self.lo, self.hi))

    def desc(self) -> str:
        return f"{{{self.lo}, ..., {self.hi}}}"

    def pretty(self) -> str:
        return f"{{{self.lo}, {ELLIPSIS}, {self.hi}}}".replace("-", MINUS)


@dataclass(frozen=True)
class ILU:
    """Log-uniform integer in [lo, hi] (1 <= lo < hi)."""

    lo: int
    hi: int

    def sample(self, rng: Random) -> float:
        return float(min(int(LU(self.lo, self.hi + 1).sample(rng)), self.hi))

    def desc(self) -> str:
        return f"{{{_g(self.lo)}, ..., {_g(self.hi)}}} (log)"

    def pretty(self) -> str:
        return f"{{{_u(self.lo)}, {ELLIPSIS}, {_u(self.hi)}}}"


@dataclass(frozen=True)
class Each:
    """Each integer in [lo, hi] in turn, from lo again for each new `rng` (one per sampling
    run), so that `hi - lo + 1` samples have each one once."""

    lo: int
    hi: int
    # the `rng` of the current run, and the number of samples drawn with it
    _run: list[Any] = field(
        default_factory=lambda: [None, 0], compare=False, repr=False
    )

    def sample(self, rng: Random) -> float:
        if self._run[0] is not rng:
            self._run[:] = [rng, 0]
        i = self._run[1]
        self._run[1] += 1
        return float(self.lo + i % (self.hi - self.lo + 1))

    def desc(self) -> str:
        return f"each of {{{self.lo}, ..., {self.hi}}}"

    def pretty(self) -> str:
        return Int(self.lo, self.hi).pretty()


@dataclass(frozen=True)
class Offset:
    """c + sign * t (rounded to f64), where t is sampled from `dist`."""

    c: float
    dist: Dist
    sign: int = 1

    def sample(self, rng: Random) -> float:
        return self.c + self.sign * self.dist.sample(rng)

    def desc(self) -> str:
        return f"{_g(self.c)} {'+' if self.sign > 0 else '-'} {self.dist.desc()}"

    def pretty(self) -> str:
        return f"{_u(self.c)} {'+' if self.sign > 0 else MINUS} {self.dist.pretty()}"


@dataclass(frozen=True)
class TailInt(Int):
    """Weighted counts through 1000 and at three larger values, optionally including fractions."""

    lo: int = 1
    hi: int = field(default=1000, init=False)
    fractional: bool = False
    large: ClassVar[tuple[int, ...]] = (2000, 4000, 10000)

    @override
    def sample(self, rng: Random) -> float:
        # Reserve eight Sobol strata for the minimum and one for each large value.
        small_bins, bins = 8, 128
        large_start = bins - len(self.large)
        u = bins * rng.random()
        # Use the same Sobol coordinate for the fractional draw regardless of the count.
        fraction = 4 * rng.random() if self.fractional else 1.0
        if u < small_bins:
            return float(self.lo)
        if u >= large_start:
            return float(self.large[int(u) - large_start])
        position = (u - small_bins) / (large_start - small_bins)
        i = min(self.lo + int(position * (self.hi - self.lo + 1)), self.hi)
        if fraction < 1 and i < self.hi:
            return i + fraction
        return float(i)

    @override
    def desc(self) -> str:
        base = U(self.lo, self.hi).desc() if self.fractional else super().desc()
        return f"{base} or {{{', '.join(map(str, self.large))}}}"

    @override
    def pretty(self) -> str:
        base = U(self.lo, self.hi).pretty() if self.fractional else super().pretty()
        return f"{base} \u222a {{{', '.join(map(_u, self.large))}}}"


@dataclass(frozen=True)
class TailProbability:
    """Log-uniform distance to 0 or 1, with equal probability of either tail."""

    distance: ClassVar[LU] = LU(1e-13, 1e-3)

    def sample(self, rng: Random) -> float:
        q = self.distance.sample(rng)
        if rng.random() < 0.5:
            return q
        # Round the endpoints inward so the binary64 complement stays in the band.
        lo = math.nextafter(1.0 - self.distance.hi, 1.0)
        hi = math.nextafter(1.0 - self.distance.lo, 0.0)
        return max(lo, min(hi, 1.0 - q))

    def desc(self) -> str:
        q = self.distance.desc()
        return f"{q} or 1 - {q}"

    def pretty(self) -> str:
        q = self.distance.pretty()
        return f"{q} \u222a (1 {MINUS} {q}) (log)"


def _g(x: float) -> str:
    """Short repr of a domain bound."""
    if x == int(x) and abs(x) < 1e6:
        return str(int(x))
    s = f"{x:.4g}"
    return s.replace("e+", "e").replace("e-0", "e-").replace("e0", "e")


def _u(x: float) -> str:
    """Unicode repr of a domain bound, e.g. 10^-3 with a superscript exponent."""
    sign = MINUS if x < 0 else ""
    a = abs(x)
    named = {
        math.pi: "\u03c0",
        2 * math.pi: "2\u03c0",
        math.pi / 2: "\u03c0/2",
        -INV_E: "1/e",
    }
    if a in named:
        return sign + named[a]
    e = round(math.log10(a)) if a else 0
    if (e <= -3 or e >= 4) and a == float(f"1e{e}"):
        return f"{sign}10{str(e).translate(SUP)}"
    return sign + _g(a)


def _is_log(d: Dist) -> bool:
    return isinstance(d, (LU, ILU)) or (isinstance(d, Offset) and _is_log(d.dist))


def array(name: str, dist: Dist, inf: str = "", length: str = "\u207f") -> str:
    """The pretty domain of an array of `length` elements of `dist`, or of the set `inf`."""
    s = dist.pretty() + (f" \u222a {{{inf}}}" if inf else "")
    if inf or not s.startswith(("[", f"{PM}[")):
        s = f"({s})"
    return nobreak(name, IN, s + length) + (" (log)" if _is_log(dist) else "")


class Domain:
    """Independent per-argument distributions, or a custom `sampler(rng) -> args`.

    `call` overrides the function name passed to the dump programs (e.g. for an integer-degree
    variant), and `cpp=False` marks a variant that xsf does not have. `bench_n` caps the
    Sobol net for comparisons whose reference implementation is slow. `edges` gives fixed inputs
    to include alongside the samples. `backward(args, root)` is set by `root_domain` with
    `unique=True`.
    """

    dists: tuple[Dist, ...]
    n: int
    bench_n: int | None
    sampler: Callable[[Random], Iterable[float]] | None
    label: str
    pretty_label: str
    call: str
    cpp: bool
    note: str
    edges: tuple[tuple[float, ...], ...]
    backward: Callable[[tuple[float, ...], float], float] | None

    def __init__(
        self,
        *dists: Dist,
        n: int = 10000,
        bench_n: int | None = None,
        sampler: Callable[[Random], Iterable[float]] | None = None,
        label: str = "",
        pretty: str = "",
        call: str = "",
        cpp: bool = True,
        note: str = "",
        edges: tuple[tuple[float, ...], ...] = (),
        backward: Callable[[tuple[float, ...], float], float] | None = None,
    ) -> None:
        self.bench_n = bench_n
        self.backward = backward
        self.note = note
        self.dists, self.n, self.sampler = dists, n, sampler
        self.label, self.pretty_label = label, pretty
        self.call, self.cpp = call, cpp
        self.edges = edges

    def desc(self, argnames: Iterable[str]) -> str:
        """Plain description; also seeds the sampling."""
        if self.label:
            return self.label
        return ", ".join(
            f"{a} in {d.desc()}" for a, d in zip(argnames, self.dists, strict=True)
        )

    def pretty(self, argnames: Iterable[str]) -> str:
        """Unicode description for the table; consecutive equal distributions are merged, but
        the real and imaginary parts of different arguments are not, to keep the lines short."""
        if self.pretty_label:
            return wrap(self.pretty_label)
        groups: list[tuple[list[str], Dist]] = []
        for a, d in zip(argnames, self.dists, strict=True):
            if groups and groups[-1][1] == d and _var(groups[-1][0][-1]) == _var(a):
                groups[-1][0].append(a)
            else:
                groups.append(([a], d))
        return wrap(
            ", ".join(
                nobreak(_pretty_names(names), IN, d.pretty())
                + (" (log)" if _is_log(d) else "")
                for names, d in groups
            )
        )

    def sample(self, rng: Random) -> tuple[float, ...]:
        if self.sampler is not None:
            return tuple(float(a) for a in self.sampler(rng))
        return tuple(d.sample(rng) for d in self.dists)

    def samples(self, rng: Random, n: int) -> list[tuple[float, ...]]:
        """The inputs for an accuracy run, capped at `n`."""
        return [self.sample(rng) for _ in range(n)]


D = Domain


def correlated(
    inputs: Domain,
    args: str,
    transform: (
        Callable[[Random, float, float], tuple[float, ...]]
        | Callable[[Random, float, float, float], tuple[float, ...]]
        | Callable[[Random, float, float, float, float], tuple[float, ...]]
        | Callable[[Random, float, float, float, float, float], tuple[float, ...]]
        | Callable[
            [Random, float, float, float, float, float, float], tuple[float, ...]
        ]
        | Callable[
            [Random, float, float, float, float, float, float, float], tuple[float, ...]
        ]
    ),
    *relations: str,
) -> Domain:
    """Transform sampled inputs, describing their ranges and the output relations."""
    names = args.split()
    pretty = [nobreak(s.replace("-", MINUS).replace("<=", "\u2264")) for s in relations]
    return D(
        sampler=lambda r: transform(r, *inputs.sample(r)),
        label=", ".join((*relations, inputs.desc(names))),
        pretty="<br>".join((*pretty, inputs.pretty(names))),
        n=inputs.n,
        call=inputs.call,
        note=inputs.note,
    )


@dataclass
class Spec:
    name: str  # a suffix "#..." distinguishes specs of the same function, e.g. for complex input
    args: tuple[str, ...]
    ref: RefFn  # its source is part of the cache key of the references
    domains: list[Domain]
    section: str
    std: bool = False  # has a Rust std equivalent
    cpp: bool = True  # has an xsf (C++) equivalent
    complex: bool = False  # complex-valued
    componentwise: bool = False  # scores the real and imaginary parts separately
    timeout: int = 30
    note: str = ""  # space-separated keys into NOTES
    rust: ClassVar[bool] = True

    @property
    def func(self) -> str:
        """The function name, without the "#..." suffix."""
        return self.name.split("#")[0]

    @property
    def f32(self) -> bool:
        return self.name.endswith("#f32")

    @property
    def notes(self) -> list[str]:
        """The keys into NOTES, with that of the componentwise error."""
        return self.note.split() + (["componentwise"] if self.componentwise else [])


class _SpecOptions(TypedDict, total=False, closed=True):
    std: bool
    cpp: bool
    complex: bool
    componentwise: bool
    timeout: int
    note: str


def wdps(extra: int) -> PrecisionManager:
    return mp.workdps(mp.mp.dps + extra)


def xd(*a: mp.mpf | float) -> int:
    """Extra digits needed for arguments of magnitude |a|."""
    m = max([abs(float(x)) for x in a] + [1.0])
    return int(math.log10(m)) + 5 if m > 1 else 5


def _envelope(v: mp.mpf | float, x: mp.mpf | float) -> mp.mpf:
    """Bessel modulus sqrt(J_v^2 + Y_v^2), the local amplitude of J_v and Y_v."""
    return require_mpf(mp.sqrt(mp.besselj(v, x) ** 2 + mp.bessely(v, x) ** 2))


def _osc(f: Value, v: mp.mpf | int, x: mp.mpf) -> RealRef:
    """Use the Bessel modulus as error scale in the oscillatory region |x| > |v|."""
    f = require_mpf(f)
    x = abs(x)
    return (f, _envelope(v, x)) if x > abs(v) else f


def r_gamma(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.gamma(x)


def r_gammaln(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return (
            require_mpf(mp.log(abs(mp.gamma(x))))
            if abs(x) < 1e5
            else mp.re(mp.loggamma(x))
        )


def r_rgamma(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.rgamma(x)


def r_digamma(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.digamma(x)


def r_trigamma(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.psi(1, x)


def _arb_ln_sub_digamma(x: flint.arb) -> flint.arb:
    return x.log() - x.digamma()


def r_ln_sub_digamma(x: mp.mpf) -> mp.mpf:
    # Subtracting at x = 1e300 loses about 1000 bits.
    with flint.ctx.workprec(2048):
        return mp.mpf(_arb_ln_sub_digamma(flint.arb(x)))


def r_digammainv(y: mp.mpf) -> mp.mpf:
    # Newton on digamma(x) = y, from Minka's initial guess
    with wdps(20):
        x = mp.exp(y) + mp.mpf(1) / 2 if y >= -2.22 else -1 / (y + mp.euler)
        for _ in range(200):
            dx = (mp.digamma(x) - y) / mp.psi(1, x)
            x -= dx
            if abs(dx) < abs(x) * mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        return x


def r_beta(a: mp.mpf, b: mp.mpf) -> mp.mpf:
    with wdps(xd(a, b)):
        return mp.beta(a, b)


def r_betaln(a: mp.mpf, b: mp.mpf) -> mp.mpf:
    with wdps(xd(a, b)):
        return require_mpf(mp.log(abs(mp.beta(a, b))))


def _arb_multibetaln(*alpha: flint.arb) -> flint.arb:
    return sum(a.lgamma() for a in alpha) - sum(alpha, flint.arb(0)).lgamma()


def r_multibetaln(*alpha: mp.mpf) -> tuple[mp.mpf, int]:
    return _arb("multibetaln", *alpha), 1


def r_binom(n: mp.mpf, k: mp.mpf) -> mp.mpf:
    with wdps(xd(n, k)):
        return mp.binomial(n, k)


def _binomln_exact(n: mp.mpf | flint.arb, k: mp.mpf | flint.arb) -> str | None:
    # Enough bits to subtract any two binary64 inputs exactly for pole detection.
    with mp.workprec(2099):
        n, k = mp.mpf(n), mp.mpf(k)
        h = n - k
        if n < 0 and mp.isint(n):
            if k < 0 or not mp.isint(k):
                return "nan"
            if n == -1:
                return "0"
        elif (k < 0 and mp.isint(k)) or (h < 0 and mp.isint(h)):
            return "-inf"
        if k == 0 or h == 0:
            return "0"
    return None


def r_binomln(n: mp.mpf, k: mp.mpf) -> mp.mpf:
    exact = _binomln_exact(n, k)
    if exact is not None:
        return mp.mpf(exact)
    return mp.mpf(_arb_ball(_binomln_lgamma, (n, k), mp.mp.prec))


def _arb_binomln(n: flint.arb, k: flint.arb) -> flint.arb:
    exact = _binomln_exact(n, k)
    if exact is not None:
        return flint.arb(exact)
    return _arb_ball(_binomln_lgamma, (n, k), flint.ctx.prec)


def _binomln_lgamma(n: flint.arb, k: flint.arb) -> flint.arb:
    if n < 0 and n.is_integer():
        # Polynomial reflection for negative integer n.
        return (k - n).lgamma() - (1 + k).lgamma() - (-n).lgamma()
    return (
        flint.acb(1 + n).lgamma().real
        - flint.acb(1 + k).lgamma().real
        - flint.acb(1 + n - k).lgamma().real
    )


def r_poch(a: mp.mpf, m: mp.mpf) -> mp.mpf:
    with wdps(xd(a, m)):
        return mp.rf(a, m)


def r_pow_rising_ln(x: mp.mpf, d: mp.mpf) -> mp.mpf:
    return _mp_pow_ln(_arb_pow_rising_ln(x, d, mp.mp.prec))


def r_pow_falling_ln(x: mp.mpf, m: mp.mpf) -> mp.mpf:
    return _mp_pow_ln(_arb_pow_falling_ln(x, m, mp.mp.prec))


def _mp_pow_ln(y: flint.arb) -> mp.mpf:
    if not y.is_finite():
        return mp.mpf("-inf" if y < 0 else "inf")
    return mp.mpf(y)


def _arb_pow_falling_ln(
    x: mp.mpf | flint.arb, m: mp.mpf | flint.arb, bits: int | None = None
) -> flint.arb:
    bits = bits or flint.ctx.prec
    with flint.ctx.workprec(max(2099, 2 * bits)):
        return -_arb_pow_rising_ln(flint.arb(x) + 1, -m, bits)


def _arb_pow_rising_ln(
    x: mp.mpf | flint.arb, d: mp.mpf | flint.arb, bits: int | None = None
) -> flint.arb:
    with flint.ctx.workprec(2099):
        x, d = flint.arb(x), flint.arb(d)
        y = x + d
        x_pole = x <= 0 and x.is_integer()
        y_pole = y <= 0 and y.is_integer()
        reflected_x = 1 - x
    if x_pole != y_pole:
        return flint.arb("-inf" if x_pole else "inf")
    if d == 0 or (d == 1 and abs(x) == 1) or (d == -1 and abs(y) == 1):
        return flint.arb(0)
    if x_pole:
        return _arb_ball(
            lambda x, d: -_pow_rising_ln_lgamma(x, -d),
            (reflected_x, d),
            bits or flint.ctx.prec,
        )
    return _arb_ball(_pow_rising_ln_lgamma, (x, d), bits or flint.ctx.prec)


def _pow_rising_ln_lgamma(x: flint.arb, d: flint.arb) -> flint.arb:
    return flint.acb(x + d).lgamma().real - flint.acb(x).lgamma().real


def r_erf(x: mp.mpf) -> mp.mpf:
    return mp.erf(x)


def r_erfc(x: mp.mpf) -> mp.mpf:
    return mp.erfc(x)


def r_erfcx(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.exp(x * x) * mp.erfc(x)


def _ncdf_inv(p: mp.mpf) -> mp.mpf:
    """x such that ncdf(x) = p, for 0 < p < 1; Newton in log space."""
    with wdps(20):
        x = require_mpf(
            mp.sqrt(2) * mp.erfinv(2 * p - 1) if p > 1e-20 else -mp.sqrt(-2 * mp.log(p))
        )
        for _ in range(200):
            c = mp.ncdf(x)
            dx = require_mpf(mp.log(c) - mp.log(p)) * c / mp.npdf(x)
            x -= dx
            if abs(dx) <= abs(x) * mp.mpf(10) ** (-mp.mp.dps + 5):
                break
        return x


def r_erfinv(y: mp.mpf) -> mp.mpf:
    # erfinv(y) = ndtri((1 + y) / 2) / sqrt(2); 1 + y is exact at this precision
    with mp.workdps(400):
        s2 = require_mpf(mp.sqrt(2))
        if y < 0:
            return -_ncdf_inv((1 - y) / 2) / s2
        return _ncdf_inv((1 + y) / 2) / s2


def r_erfcinv(y: mp.mpf) -> mp.mpf:
    # erfcinv(y) = -ndtri(y / 2) / sqrt(2)
    with mp.workdps(400):
        s2 = require_mpf(mp.sqrt(2))
        if y > 1:
            return _ncdf_inv(1 - y / 2) / s2
        return -_ncdf_inv(y / 2) / s2


def r_ndtr(x: mp.mpf) -> mp.mpf:
    return mp.ncdf(x)


def r_ndtri(p: mp.mpf) -> mp.mpf:
    with mp.workdps(400):
        return _ncdf_inv(p)


def r_log_ndtr(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return require_mpf(mp.log1p(-mp.ncdf(-x)) if x > 0 else mp.log(mp.ncdf(x)))


def r_expm1(x: mp.mpf) -> mp.mpf:
    return mp.expm1(x)


def r_log1p(x: mp.mpf) -> mp.mpf:
    return require_mpf(mp.log1p(x))


def r_cbrt(x: mp.mpf) -> mp.mpf:
    return require_mpf(mp.cbrt(x) if x >= 0 else -mp.cbrt(-x))


def r_exp2(x: mp.mpf) -> mp.mpf:
    with wdps(5):
        return require_mpf(mp.power(2, x))


def r_exp10(x: mp.mpf) -> mp.mpf:
    with wdps(5):
        return require_mpf(mp.power(10, x))


def r_sinpi(x: mp.mpf) -> mp.mpf:
    return mp.sinpi(x)


def r_cospi(x: mp.mpf) -> mp.mpf:
    return mp.cospi(x)


def r_cosine_cdf(x: mp.mpf) -> mp.mpf:
    return (mp.pi + x + mp.sin(x)) / (2 * mp.pi)


def r_cosine_invcdf(p: mp.mpf) -> mp.mpf:
    # x = t - pi, where g(t) = t - sin(t) = 2 pi p; Newton on the convex g for t in [0, pi]
    if p > 0.5:
        return -r_cosine_invcdf(1 - p)
    with wdps(20):
        y = 2 * mp.pi * p
        eps = mp.mpf(10) ** (-mp.mp.dps + 5)

        def g(t: mp.mpf) -> mp.mpf:
            if t > 0.5:
                return t - mp.sin(t)
            # series, to avoid the cancellation for small t
            s, term, k = mp.mpf(0), t**3 / 6, 1
            while abs(term) > eps * s:
                s += term
                term *= -t * t / ((2 * k + 2) * (2 * k + 3))
                k += 1
            return s

        t = min(require_mpf(mp.cbrt(6 * y)), +mp.pi)
        for _ in range(1000):
            dt = (g(t) - y) / (2 * mp.sin(t / 2) ** 2)
            t -= dt
            if abs(dt) <= eps * t:
                break
        return t - mp.pi


def r_j0(x: mp.mpf) -> RealRef:
    return _osc(mp.besselj(0, x), 0, x)


def r_j1(x: mp.mpf) -> RealRef:
    return _osc(mp.besselj(1, x), 1, x)


def r_y0(x: mp.mpf) -> RealRef:
    return _osc(mp.bessely(0, x), 0, x)


def r_y1(x: mp.mpf) -> RealRef:
    return _osc(mp.bessely(1, x), 1, x)


def r_jv(v: mp.mpf, x: mp.mpf) -> RealRef:
    with wdps(xd(v, x)):
        return _osc(mp.besselj(v, x), v, x)


def r_yv(v: mp.mpf | int, x: mp.mpf) -> RealRef:
    with wdps(xd(v, x)):
        return _osc(mp.bessely(v, x), v, x)


def r_iv(v: mp.mpf | int, x: mp.mpf) -> mp.mpf:
    with wdps(xd(v, x)):
        return require_mpf(mp.besseli(v, x))


def r_bessel_i_ln(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _arb("bessel_i_ln", v, x)


def _arb_bessel_i_ln(v: flint.arb, x: flint.arb) -> flint.arb:
    y = x.bessel_i(v, scaled=True)
    if y < 0:
        raise ValueError("I_v(x) is negative")
    return y.log() + x


def r_bessel_k_ln(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _arb("bessel_k_ln", v, x)


def r_kv(v: mp.mpf | int, x: mp.mpf) -> mp.mpf:
    with wdps(xd(v, x)):
        return require_mpf(mp.besselk(v, x))


def r_i0(x: mp.mpf) -> mp.mpf:
    return mp.besseli(0, x)


def r_i1(x: mp.mpf) -> mp.mpf:
    return mp.besseli(1, x)


def r_k0(x: mp.mpf) -> mp.mpf:
    return require_mpf(mp.besselk(0, x))


def r_k1(x: mp.mpf) -> mp.mpf:
    return require_mpf(mp.besselk(1, x))


def r_struve_h(v: mp.mpf, x: mp.mpf) -> RealRef:
    with wdps(xd(v, x) + 20):
        return _osc(mp.struveh(v, x), v, x)


def r_struve_l(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(xd(v, x) + 20):
        return require_mpf(mp.struvel(v, x))


def _lommel_s(mu: mp.mpf, nu: mp.mpf, x: mp.mpf, second: bool) -> mp.mpf:
    # DLMF 11.9.3 and 11.9.5. The absolute series grows like exp(x).
    with flint.ctx.workprec(1984):
        m, n, z = (flint.arb(float(t)) for t in (mu, nu, x))
        a, b = (m - n + 1) / 2, (m + n + 1) / 2
        y = z ** (m + 1) / (4 * a * b) * (-z * z / 4).hypgeom([1], [a + 1, b + 1])
        if second:
            sin, cos = ((m - n) / 2).sin_cos_pi()
            c = flint.arb(2) ** (m - 1) * a.gamma() * b.gamma()
            y += c * (sin * z.bessel_j(n) - cos * z.bessel_y(n))
        if y.rel_accuracy_bits() < 100:
            raise ArithmeticError("insufficient precision in Lommel series")
        return mp.mpf(y)


def r_lommel_s1(mu: mp.mpf, nu: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _lommel_s(mu, nu, x, False)


def r_lommel_s2(mu: mp.mpf, nu: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _lommel_s(mu, nu, x, True)


def _lommel(n: SupportsInt, w: SupportsFloat, z: SupportsFloat, v: bool) -> mp.mpf:
    # Start at J_0, J_1 and retain guard bits for forward recurrence past the turning point.
    with flint.ctx.workprec(1984):
        n, w, z = int(n), flint.arb(float(w)), flint.arb(float(z))
        r = z / w if v else w / z
        # Include the generating-function term in the stopping test even when it cancels.
        s, sign = flint.arb(0), 1
        if abs(r) > 1:
            theta = (w + z**2 / w) / 2
            s = (theta - n * flint.arb.pi() / 2).cos()
            n, r, sign = 2 - n, 1 / r, (-1) ** n
        j, jp = z.bessel_j(0), z.bessel_j(1)
        for k in range(3000):
            if j.rel_accuracy_bits() < 350:
                j, jp = z.bessel_j(k), z.bessel_j(k + 1)
            if (k - n) % 2 == 0:
                t = sign * (-1) ** ((k - n) // 2) * j
                if 0 < k <= -n:
                    s += t / r**k
                if k >= n:
                    term = t * r**k
                    s += term
                    if k > max(abs(n), abs(z)) and abs(term) < abs(s) * 2.0**-300:
                        break
            j, jp = jp, 2 * (k + 1) * jp / z - j
        else:
            raise ArithmeticError("Lommel series did not converge")
        if s.rel_accuracy_bits() < 100:
            raise ArithmeticError("insufficient precision in Lommel series")
        return mp.mpf(s)


def r_lommel_u(n: mp.mpf, w: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _lommel(n, w, z, False)


def r_lommel_v(n: mp.mpf, w: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _lommel(n, w, z, True)


def r_anger_j(v: mp.mpf, x: mp.mpf) -> RealRef:
    with wdps(xd(v, x) + 20):
        if x == 0:
            f = mp.mpf(1) if v == 0 else mp.sinpi(v) / (mp.pi * v)
        else:
            f = mp.angerj(v, x)
        return _osc(f, v, x)


def r_weber_e(v: mp.mpf, x: mp.mpf) -> RealRef:
    with wdps(xd(v, x) + 20):
        if x == 0:
            f = mp.mpf(0) if v == 0 else (1 - mp.cospi(v)) / (mp.pi * v)
        else:
            f = mp.webere(v, x)
        return _osc(f, v, x)


def r_hurwitz_zeta(x: mp.mpf, q: mp.mpf) -> mp.mpf:
    # direct Euler-Maclaurin; mpmath's zeta(s, a) is inaccurate for large a at dps < ~80
    with wdps(xd(x, q) + 30):
        N = 60
        s = require_mpf(mp.fsum((q + k) ** -x for k in range(N)))
        w = q + N
        s += require_mpf(w ** (1 - x)) / (x - 1) + require_mpf(w**-x) / 2
        fac = x
        t = require_mpf(w ** (-x - 1))
        for k in range(1, 25):
            s += mp.bernoulli(2 * k) / mp.factorial(2 * k) * fac * t
            fac *= (x + 2 * k - 1) * (x + 2 * k)
            t /= w * w
        return s


def r_riemann_zeta(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.zeta(x)


def r_dirichlet_eta(s: mp.mpf) -> mp.mpf:
    return _arb("dirichlet_eta", s)


def r_dirichlet_beta(s: mp.mpf) -> mp.mpf:
    return _arb("dirichlet_beta", s)


def r_zetac(x: mp.mpf) -> mp.mpf:
    # zeta(x) - 1 ~ 2^-x for large x: add enough digits to resolve it
    with wdps(xd(x) + (int(x * 0.302) if x > 0 else 0)):
        return mp.zeta(x) - 1


def r_expi(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.ei(x)


@cache
def _gram_denominator(k: int, bits: int) -> flint.arb:
    with flint.ctx.workprec(bits):
        return k * flint.arb(k + 1).zeta()


def _arb_riemann_siegel_theta(t: flint.arb) -> flint.arb:
    return flint.acb(0.25, t / 2).lgamma().imag - t / 2 * flint.arb.pi().log()


def _arb_riemann_r(x: flint.arb) -> flint.arb:
    # Gram's series loses up to about 1100 bits for binary64 x < 1.
    bits = flint.ctx.prec
    with flint.ctx.workprec(bits + (1152 if x < 1 else 32)):
        t = x.log()
        tol = flint.arb(2) ** -bits
        term = total = flint.arb(1)
        for k in range(1, 4096):
            term *= t / k
            total += term / _gram_denominator(k, flint.ctx.prec)
            # Bound the remaining exponential tail by a geometric series.
            if k > 2 * abs(t) and abs(term) < tol:
                return total + flint.arb(0, abs(term).upper())
    raise NoConvergence


def r_expn(n: mp.mpf, x: mp.mpf) -> mp.mpf:
    # quadrature: mpmath's expint(n, x) is badly wrong for n ~ x >~ 100
    with wdps(10):
        if n <= 1 or x < 1:
            return require_mpf(mp.expint(int(n), x))
        s = x + n
        pts = [1, 1 + 1 / s, 1 + 10 / s, 1 + 100 / s, 1 + 1000 / s, mp.inf]
        return mp.exp(-x) * mp.quad(
            lambda t: mp.exp(-x * (t - 1)) * require_mpf(t**-n), pts
        )


def _gammainc_series(a: mp.mpf, x: mp.mpf) -> mp.mpf:
    """P(a, x) via the power series (DLMF 8.11.4)."""
    with wdps(xd(a, x) * 2):
        t = s = mp.mpf(1)
        k = 0
        while t > mp.eps * s:
            k += 1
            t *= x / (a + k)
            s += t
        return require_mpf(mp.exp(a * mp.log(x) - x - mp.loggamma(a + 1)) * s)


def _gammainc_pq(a: mp.mpf, x: mp.mpf, upper: bool) -> mp.mpf:
    """P(a, x) or Q(a, x), to the mpmath precision: Q with Arb, and P as 1 - Q, or where P is
    too small for that, with the series (Arb's P is wrong for large a and x < a)."""
    # 1 - Q for P down to 2^(-15 mp.prec), i.e. about 1e-760 at 50 digits
    for k in (2, 4, 8, 16):
        with flint.ctx.workprec(k * mp.mp.prec):
            q = flint.arb(x).gamma_upper(flint.arb(a), regularized=1)
            y = q if upper else 1 - q
            if y.rel_accuracy_bits() >= mp.mp.prec:
                return mp.mpf(y.mid())
    assert not upper, (a, x)
    return _gammainc_series(a, x)


def r_gammainc(a: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _gammainc_pq(a, x, False)


def r_gammaincc(a: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _gammainc_pq(a, x, True)


def _arb_gammainc_da(a: flint.arb, x: flint.arb) -> flint.arb:
    """The central difference in a with step h = 2^(-prec/3), whose relative error O(h^2) is
    negligible, of P = x^a e^-x 1F1(1; a + 1; x) / Gamma(a + 1) (DLMF 8.5.1, 13.6.5) for
    x < a / 2, where Q is close to 1, else of -Q (Arb's gamma_lower is wrong for large a and
    x < a)."""
    h = flint.arb(2) ** -(flint.ctx.prec // 3)

    def p(s: flint.arb) -> flint.arb:
        if 2 * x < a:
            return x**s * (-x).exp() * x.hypgeom_1f1(1, s + 1, regularized=True)
        return -x.gamma_upper(s, regularized=1)

    return (p(a + h) - p(a - h)) / (2 * h)


def r_gammainc_da(a: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _arb("gammainc_da", a, x)


def _log_gammainc_pq(a: mp.mpf, x: mp.mpf, upper: bool) -> mp.mpf:
    """ln P(a, x) or ln Q(a, x), as the log1p of minus the complement where that is smaller."""
    y = _gammainc_pq(a, x, upper)
    return require_mpf(
        mp.log1p(-_gammainc_pq(a, x, not upper)) if y > 0.5 else mp.log(y)
    )


def r_log_gammainc(a: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _log_gammainc_pq(a, x, False)


def r_log_gammaincc(a: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _log_gammainc_pq(a, x, True)


def _cf_betainc(a: mp.mpf, b: mp.mpf, x: mp.mpf, y: mp.mpf) -> mp.mpf:
    """I_x(a, b), with y = 1 - x, via the modified Lentz continued fraction (DLMF 8.17.22)."""
    if x == 0:
        return mp.mpf(0)
    lbeta = require_mpf(mp.loggamma(a) + mp.loggamma(b) - mp.loggamma(a + b))
    lpre = require_mpf(a * mp.log(x) + b * mp.log(y) - mp.log(a) - lbeta)
    tiny = mp.mpf(10) ** (-2 * mp.mp.dps)
    eps = mp.mpf(10) ** (-mp.mp.dps + 3)

    def clamp(t: mp.mpf) -> mp.mpf:
        return tiny if abs(t) < tiny else t

    c = mp.mpf(1)
    d = 1 / clamp(1 - (a + b) * x / (a + 1))
    h = d
    m = 0
    while True:
        m += 1
        m2 = 2 * m
        aa = m * (b - m) * x / ((a + m2 - 1) * (a + m2))
        d = 1 / clamp(1 + aa * d)
        c = clamp(1 + aa / c)
        h *= d * c
        aa = -(a + m) * (a + b + m) * x / ((a + m2) * (a + m2 + 1))
        d = 1 / clamp(1 + aa * d)
        c = clamp(1 + aa / c)
        de = d * c
        h *= de
        if abs(de - 1) < eps or m > 10**7:
            break
    return mp.exp(lpre) * h


def _betainc(a: mp.mpf, b: mp.mpf, x: mp.mpf, y: mp.mpf) -> mp.mpf:
    """I_x(a, b), given y = 1 - x, so that x and y can both be computed without cancellation."""
    with wdps(xd(a, b) * 2 + 10):
        if x < (a + 1) / (a + b + 2):
            return _cf_betainc(a, b, x, y)
        return 1 - _cf_betainc(b, a, y, x)


def r_betainc(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _betainc(a, b, x, 1 - x)


def r_betaincc(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    # 1 - I_x(a, b) = I_{1-x}(b, a) (DLMF 8.17.4), so the CF is of the smaller of the two
    return _betainc(b, a, 1 - x, x)


def _arb_log_beta_lower(
    a: flint.arb, b: flint.arb, x: flint.arb, y: flint.arb
) -> flint.arb:
    if x <= y:
        return x.beta_lower(a, b, regularized=True).log()
    # Below the mean, the positive 2F1 series in DLMF 8.17.8 avoids slow continuation at x > 1/2.
    # Its term ratios lie between x and x (a + b) / (a + 1).
    r = x * ((a + b) / (a + 1)).max(flint.arb(1))
    tail = r / (1 - r)
    tol = flint.arb(2) ** -256
    term = total = flint.arb(1)
    n = 0
    while term * tail > total * tol:
        term *= x * (a + b + n) / (a + 1 + n)
        total += term
        n += 1
    total += flint.arb(0, (term * tail).upper())
    return total.log() + a * x.log() + b * y.log() - a.log() - _arb_multibetaln(a, b)


def _arb_betainc_dab(
    a: flint.arb, b: flint.arb, x: flint.arb, wrt_b: bool
) -> flint.arb:
    """The central difference in a, or in b if wrt_b, with step h = 2^(-prec/3) min(a, b, 1),
    whose relative error O((h / min(a, b, 1))^2) is negligible, of I_x(a, b) for x at or below the
    mean, else of I_x(a, b) - 1 = -I_(1-x)(b, a) (DLMF 8.17.4)."""
    h = flint.arb(2) ** -(flint.ctx.prec // 3) * min(a, b, flint.arb(1))
    y = 1 - x

    def tail(s: flint.arb, t: flint.arb) -> flint.arb:
        if a * y >= b * x:
            return x.beta_lower(s, t, regularized=True)
        return -y.beta_lower(t, s, regularized=True)

    if wrt_b:
        return (tail(a, b + h) - tail(a, b - h)) / (2 * h)
    return (tail(a + h, b) - tail(a - h, b)) / (2 * h)


def _arb_log_betainc(
    a: flint.arb, b: flint.arb, x: flint.arb, upper: bool = False
) -> flint.arb:
    with flint.ctx.workprec(max(2048, flint.ctx.prec)):
        y = 1 - x
        if upper:
            a, b, x, y = b, a, y, x
        # Near the mean either tail fits in the working precision. Use the smaller argument.
        d = a * y - b * x
        reflect = y < x if d * d * (a + b + 1) <= 36 * a * b else d < 0
        if reflect:
            return (-_arb_log_beta_lower(b, a, y, x).exp()).log1p()
        return _arb_log_beta_lower(a, b, x, y)


def r_fdtr(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _betainc(a / 2, b / 2, a * x / (b + a * x), b / (b + a * x))


def r_fdtrc(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _betainc(b / 2, a / 2, b / (b + a * x), a * x / (b + a * x))


def r_ellipk(m: mp.mpf) -> mp.mpf:
    with wdps(xd(m)):
        return require_mpf(mp.ellipk(m))


def r_ellipe(m: mp.mpf) -> mp.mpf:
    with wdps(xd(m)):
        return require_mpf(mp.ellipe(m))


def r_ellipkinc(phi: mp.mpf, m: mp.mpf) -> mp.mpf:
    with wdps(xd(phi, m)):
        return require_mpf(mp.ellipf(phi, m))


def r_ellipeinc(phi: mp.mpf, m: mp.mpf) -> mp.mpf:
    with wdps(xd(phi, m)):
        return require_mpf(mp.ellipe(phi, m))


def r_ellippi(n: mp.mpf, m: mp.mpf) -> mp.mpf:
    return mp.mpf(
        _arb_ball(lambda n, m: flint.acb.elliptic_pi(n, m).real, (n, m), mp.mp.prec)
    )


def r_ellippiinc(n: mp.mpf, phi: mp.mpf, m: mp.mpf) -> mp.mpf:
    return mp.mpf(
        _arb_ball(
            lambda n, phi, m: flint.acb.elliptic_pi_inc(n, phi, m).real,
            (n, phi, m),
            mp.mp.prec,
        )
    )


def _lame(
    h2: mp.mpf, k2: mp.mpf, n: SupportsInt, p: SupportsInt
) -> tuple[int, int, int, list[mp.mpf]]:
    """E^p_n as (e0, e1, e2, R): E(s) = s^e0 |s^2 - h2|^(e1/2) |s^2 - k2|^(e2/2) R(s^2), the
    type (K, L, M, N, in SciPy's order of p, see DLMF 29.12.1) and the monic polynomial R.

    Not SciPy's method: in y = s^2, with A = y - h2 and B = y - k2, the Lame equation for E is
    T R = -a R, with T = 4 y A B R'' + Q1 R' + Q0 R, where
    Q1 = 2 (1 + 2 e0) A B + 2 y ((1 + 2 e1) B + (1 + 2 e2) A) and
    Q0 = (e0 + e1 + 2 e0 e1) B + (e0 + e2 + 2 e0 e2) A + (e1 + e2 + 2 e1 e2 - n (n + 1)) y.
    T maps the polynomials of degree m = (n - e0 - e1 - e2) / 2 to themselves, so R is an
    eigenvector of its matrix; p counts up the eigenvalues a within each type."""
    n, p = int(n), int(p)
    r = n // 2
    for e1, e2, size in [(0, 0, r + 1), (1, 0, n - r), (0, 1, n - r), (1, 1, r)]:
        if p <= size:
            break
        p -= size
    e0 = (n - e1 - e2) % 2
    m = (n - e0 - e1 - e2) // 2
    prod, total = h2 * k2, h2 + k2
    # the coefficients (ascending in y) of R, R', and R'' in T R
    q0 = [
        -(e0 + e1 + 2 * e0 * e1) * k2 - (e0 + e2 + 2 * e0 * e2) * h2,
        2 * (e0 + e1 + e2 + e0 * e1 + e0 * e2 + e1 * e2) - n * (n + 1),
    ]
    q1 = [
        2 * (1 + 2 * e0) * prod,
        -2 * (1 + 2 * e0) * total - 2 * (1 + 2 * e1) * k2 - 2 * (1 + 2 * e2) * h2,
        2 * (1 + 2 * e0) + 4 * (1 + e1 + e2),
    ]
    q2 = [0, 4 * prod, -4 * total, 4]
    t = mp.zeros(m + 1, m + 1)
    for j in range(m + 1):
        # T y^j = Q0 y^j + j Q1 y^(j - 1) + j (j - 1) 4 y A B y^(j - 2), without the y^(m + 1)
        # term, which vanishes for j = m
        for d, q in enumerate([q0, q1, q2]):
            for i, c in enumerate(q):
                if 0 <= i + j - d <= m:
                    t[i + j - d, j] += mp.ff(j, d) * c
    ev, er = mp.eig(t)
    # the p-th smallest a = -ev
    j = sorted(range(m + 1), key=lambda i: -mp.re(ev[i]))[p - 1]
    return e0, e1, e2, [mp.re(er[i, j] / er[m, j]) for i in range(m + 1)]


def _lame_eval(
    lame: tuple[int, int, int, list[mp.mpf]], s: mp.mpf, a: mp.mpf, b: mp.mpf
) -> mp.mpf:
    """E(s) of `_lame` with the prefactor signs +1, given a = s^2 - h2 and b = s^2 - k2."""
    e0, e1, e2, r = lame
    psi = require_mpf(s**e0 * mp.sqrt(abs(a)) ** e1 * mp.sqrt(abs(b)) ** e2)
    return psi * mp.polyval(r[::-1], s * s)


def r_ellip_harm(
    h2: mp.mpf,
    k2: mp.mpf,
    n: mp.mpf,
    p: mp.mpf,
    s: mp.mpf,
    signm: mp.mpf,
    signn: mp.mpf,
) -> RealRef:
    """E^p_n(s) of `_lame`, with the scale max |E| on [0, h] or [h, k] (whichever has s) if s < k;
    its zeros are there."""
    lame = _lame(h2, k2, n, p)
    sign = signm ** lame[1] * signn ** lame[2]
    e = sign * _lame_eval(lame, s, s * s - h2, s * s - k2)
    if s * s >= k2:
        return e
    # a grid of t = h sin(phi) or t^2 = h2 cos^2(theta) + k2 sin^2(theta), denser at the ends
    xs = [mp.pi / 2 * i / 128 for i in range(129)]
    if s * s < h2:
        h = require_mpf(mp.sqrt(h2))
        ts = [(h * mp.sin(x), -h2 * mp.cos(x) ** 2) for x in xs]
        pts = [(t, a, t * t - k2) for t, a in ts]
    else:
        d = k2 - h2
        pts = [
            (
                require_mpf(mp.sqrt(h2 + d * mp.sin(x) ** 2)),
                d * mp.sin(x) ** 2,
                -d * mp.cos(x) ** 2,
            )
            for x in xs
        ]
    return e, max(abs(_lame_eval(lame, *pt)) for pt in pts)


def _quad_rel(f: Callable[[mp.mpf], mp.mpf], pts: list[int | mp.mpf]) -> mp.mpf:
    """`mp.quad` to a relative tolerance: its tolerance is absolute, so f is first scaled by a
    rough integral."""
    with mp.workdps(15):
        c = mp.fabs(mp.quad(f, pts))
    return c * mp.quad(lambda x: f(x) / c, pts)


def r_ellip_harm_2(h2: mp.mpf, k2: mp.mpf, n: mp.mpf, p: mp.mpf, s: mp.mpf) -> mp.mpf:
    """(2n + 1) E(s) times the integral over t in [s, inf) of 1 / (E(t)^2 sqrt((t^2 - h2)
    (t^2 - k2))), with t^2 = k2 + v^2 and v = v_s e^x, which leaves v / (t E(t)^2 sqrt(t^2 - h2))
    dx over x in [0, inf): smooth, also for s ~ k (v_s ~ 0)."""
    lame = _lame(h2, k2, n, p)
    vs = require_mpf(mp.sqrt(s * s - k2))

    def f(x: mp.mpf) -> mp.mpf:
        v = vs * mp.exp(x)
        t = require_mpf(mp.sqrt(k2 + v * v))
        a = k2 - h2 + v * v
        return v / (t * _lame_eval(lame, t, a, v * v) ** 2 * require_mpf(mp.sqrt(a)))

    # v ~ sqrt(k2) is where the integrand changes from ~1 to ~v^(-2n - 1)
    xk = require_mpf(mp.log(mp.sqrt(k2) / vs))
    pts = [0, xk, xk + 3, mp.inf] if xk > 0 else [0, 3, mp.inf]
    e = _lame_eval(lame, s, s * s - h2, vs * vs)
    return (2 * n + 1) * e * _quad_rel(f, pts)


def r_ellip_normal(h2: mp.mpf, k2: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    """8 (J2 I0 - J0 I2), the double integral split by y^2 - x^2, with the integrals Ji (of
    y^i E(y)^2 / sqrt((k2 - y^2)(y^2 - h2)) over [h, k]) and Ii (of x^i E(x)^2 /
    sqrt((h2 - x^2)(k2 - x^2)) over [0, h]); with y^2 = h2 cos^2(theta) + k2 sin^2(theta) and
    x = h sin(phi), so that their integrands are smooth."""
    lame = _lame(h2, k2, n, p)
    d = k2 - h2

    def j(i: int) -> mp.mpf:
        def f(theta: mp.mpf) -> mp.mpf:
            a, b = d * mp.sin(theta) ** 2, -d * mp.cos(theta) ** 2
            y2 = h2 + a
            return (
                require_mpf(y2 ** (i / 2 - 1 / 2))
                * _lame_eval(lame, require_mpf(mp.sqrt(y2)), a, b) ** 2
            )

        return _quad_rel(f, [0, mp.pi / 4, mp.pi / 2])

    def i_(i: int) -> mp.mpf:
        def f(phi: mp.mpf) -> mp.mpf:
            x = require_mpf(mp.sqrt(h2)) * mp.sin(phi)
            a, b = -h2 * mp.cos(phi) ** 2, x * x - k2
            return x**i * _lame_eval(lame, x, a, b) ** 2 / require_mpf(mp.sqrt(-b))

        return _quad_rel(f, [0, mp.pi / 4, mp.pi / 2])

    return 8 * (j(2) * i_(0) - j(0) * i_(2))


def _arb(name: str, *args: mp.mpf) -> mp.mpf:
    """`ARB[name]` with increasing precision, until it is accurate to the working precision."""
    y = _arb_ball(ARB[name], args, mp.mp.prec)
    assert isinstance(y, flint.arb)
    return mp.mpf(y)


def _arb_ball[BallT: flint.arb | flint.acb](
    f: _ArbFn[BallT], args: tuple[mp.mpf | flint.arb, ...], bits: int, guard: int = 0
) -> BallT:
    prec = bits + guard
    while prec <= 2**14:
        with flint.ctx.workprec(prec):
            y = f(*map(flint.arb, args))
        # (Arb reports the most accurate bits for exact infinities)
        if y.is_finite() and y.rel_accuracy_bits() >= bits:
            return y
        prec *= 2
    raise NoConvergence


def _mittag_leffler(
    a: flint.arb, b: flint.arb, x: flint.arb, y: flint.arb | None = None
) -> flint.arb | flint.acb:
    """Bound the tail geometrically once the term ratio falls below one.
    Gamma(t) / Gamma(t + a) decreases for t > 0 by log convexity."""
    # Use Hankel rays at ±7π/8 for a <= 1 and ±5π/8 for 1 < a <= 3/2.
    # The mapped rays stay at least π/16 from the negative axis, so there
    # are no residues and |s^a - z| >= |z| sin(π/16). Integrate the geometric
    # remainder against exp(-c |s|) to bound the omitted tail.
    if y is None and x < -1 and a <= 1.5:
        pi = flint.arb.pi()
        c = (pi / 8 if a <= 1 else 3 * pi / 8).cos()
        n = math.ceil(mp.mp.prec / float(a))
        m = a * (n + 1) - b + 1
        if m > 0:
            rest = m.gamma() / ((pi / 16).sin() * pi * (-x) ** (n + 1) * c**m)
            if rest < flint.arb(2) ** (-2 * mp.mp.prec):
                total = flint.arb(0)
                for k in range(n, 0, -1):
                    total = (total - (b - a * k).rgamma()) / x
                return total + flint.arb(0, rest.upper())
    z = x if y is None else flint.acb(x, y)
    tol = flint.arb(2) ** -flint.ctx.prec
    power, total = 1, 0
    for k in range(10000):
        t = a * k + b
        term = power * t.rgamma()
        total += term
        if t > 0 and abs(term) < tol:
            q = abs(z) * t.gamma() * (t + a).rgamma()
            if q < 1:
                error = flint.arb(0, (abs(term) * q / (1 - q)).upper())
                return total + (error if y is None else flint.acb(error, error))
        power *= z
    raise NoConvergence


def _hyp0f1_series(b: mp.mpf, z: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """The power series of hyp0f1 (in the working precision), and its largest term.

    For k > -b, the term ratios z / ((b + k) (k + 1)) decrease monotonically in absolute value,
    so they are at most rho (below), which bounds the rest geometrically."""
    s, t, top, k = mp.mpf(0), mp.mpf(1), mp.mpf(1), 0
    while True:
        s += t
        top = max(top, abs(t))
        t *= z / ((b + k) * (k + 1))
        k += 1
        if k > -b:
            rho = abs(z) / ((b + k) * (k + 1))
            if rho < 1 and abs(t) * rho / (1 - rho) <= mp.eps * abs(s):
                return s + t, top


def r_hyp0f1(b: mp.mpf, z: mp.mpf) -> RealRef:
    # mpmath's hyp0f1 can be far off for b < 0 < z (mpmath/mpmath#1216), so for -10^4 < b < 0 < z
    # sum the series directly, with 20 more digits than it loses to cancellation, up to 300
    # digits (else use Arb). For b <= -10^4 (where mpmath agreed with the series on all samples)
    # that takes too many terms.
    if -(10**4) < b < 0 < z:
        extra = 20
        while True:
            with wdps(extra):
                s, top = _hyp0f1_series(b, z)
                if s != 0 and top / abs(s) < mp.mpf(10) ** (extra - 15):
                    return s
            extra = (
                int(require_mpf(mp.log10(top / abs(s)))) + 20 if s != 0 else 2 * extra
            )
            if mp.mp.dps + extra > 300:
                return _arb("hyp0f1", b, z)
    # for z < 0, 0F1(; b; z) = Gamma(b) (-z)^(-v/2) J_v(x), with v = b - 1 and x = 2 sqrt(-z)
    with wdps(xd(b, z)):
        f = mp.hyp0f1(b, z)
        if z < 0 and -4 * z > (b - 1) ** 2:
            v, x = b - 1, 2 * require_mpf(mp.sqrt(-z))
            return f, abs(mp.gamma(b)) * require_mpf((-z) ** (-v / 2)) * _envelope(v, x)
        return f


def r_lambertw(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return require_mpf(mp.lambertw(x))


def r_lambertw_bp(delta: mp.mpf, k: SupportsInt) -> mp.mpf:
    branch = int(k)
    return mp.mpf(
        _arb_ball(
            lambda x: (x - 1 / flint.arb.const_e()).lambertw(branch) + 1,
            (delta,),
            mp.mp.prec,
        )
    )


def r_spence(x: mp.mpf) -> mp.mpf:
    if x == 0:
        return mp.pi**2 / 6
    # spence(x) = Li2(1 - x); for x > 1 use Li2(1 - x) = -Li2(1 - 1/x) - ln(x)^2 / 2
    with mp.workdps(mp.mp.dps + 10 + max(0, int(require_mpf(mp.log10(x))))):
        return require_mpf(
            mp.polylog(2, 1 - x)
            if x <= 1
            else -mp.polylog(2, 1 - 1 / x) - mp.log(x) ** 2 / 2
        )


def _solve(
    G: Callable[[mp.mpf], mp.mpf], a: mp.mpf, b: mp.mpf, ga: mp.mpf, gb: mp.mpf
) -> mp.mpf:
    """Root of G in [a, b], where G(a) = ga and G(b) = gb have opposite signs (the Illinois
    method, with a bisection step every fourth iteration to guarantee progress)."""
    eps = mp.mpf(10) ** (-mp.mp.dps + 5)
    tiny = mp.mpf(10) ** (-3 * mp.mp.dps)
    side = 0
    for i in range(10000):
        if ga == 0:
            return a
        if gb == 0:
            return b
        if abs(b - a) <= eps * max(abs(a), abs(b)) + tiny:
            break
        c = (a + b) / 2 if i % 4 == 3 else (a * gb - b * ga) / (gb - ga)
        gc = G(c)
        if (gc < 0) == (ga < 0):
            a, ga = c, gc
            if side == -1:
                gb /= 2
            side = -1
        else:
            b, gb = c, gc
            if side == 1:
                ga /= 2
            side = 1
    return (a * gb - b * ga) / (gb - ga)


def _invert(
    G: Callable[[mp.mpf], mp.mpf], t0: mp.mpf, step: mp.mpf | int = 1
) -> mp.mpf:
    """Root of the increasing function G, starting the search for a bracket at t0."""
    with wdps(10):
        g0 = G(t0)
        if g0 == 0:
            return t0
        d = step if g0 < 0 else -step
        for _ in range(2000):
            t1 = t0 + d
            g1 = G(t1)
            if (g1 < 0) != (g0 < 0):
                return _solve(G, t0, t1, g0, g1) if d > 0 else _solve(G, t1, t0, g1, g0)
            t0, g0, d = t1, g1, 2 * d
        raise ArithmeticError("no bracket")


def _invert_pos(
    F: Callable[[mp.mpf], mp.mpf],
    target: mp.mpf,
    x0: mp.mpf | int,
    decreasing: bool = False,
) -> mp.mpf:
    """x > 0 such that F(x) = target, for a monotonic F; the root is found in log space."""
    sign = -1 if decreasing else 1
    return mp.exp(
        _invert(lambda t: sign * (F(mp.exp(t)) - target), require_mpf(mp.log(x0)))
    )


def _invert_unit(
    F: Callable[[mp.mpf, mp.mpf], mp.mpf],
    target: mp.mpf,
    x0: mp.mpf | float,
    decreasing: bool = False,
) -> mp.mpf:
    """x in (0, 1) such that F(x, 1 - x) = target, for a monotonic F; the root is found in logit
    space, and F gets both x and 1 - x, so that neither loses precision near 0 or 1."""
    sign = -1 if decreasing else 1

    def G(s: mp.mpf) -> mp.mpf:
        x, y = 1 / (1 + mp.exp(-s)), 1 / (1 + mp.exp(s))
        return sign * (F(x, y) - target)

    s = _invert(G, require_mpf(mp.log(x0) - mp.log1p(-x0)))
    return 1 / (1 + mp.exp(-s))


def _only_root(G: Callable[[mp.mpf], mp.mpf], lo: mp.mpf, hi: mp.mpf, n: int) -> mp.mpf:
    """Root of G in [lo, hi], which must be the only sign change of G (at 30 fewer digits) on a
    grid of n + 1 points, so that the root is bracketed and, up to the grid, unique."""
    ts = [lo + (hi - lo) * k / n for k in range(n + 1)]
    with wdps(-30):
        neg = [G(t) < 0 for t in ts]
    ks = [k for k in range(n) if neg[k] != neg[k + 1]]
    if len(ks) != 1:
        raise ArithmeticError(f"{len(ks)} sign changes")
    a, b = ts[ks[0]], ts[ks[0] + 1]
    with wdps(10):
        ga, gb = G(a), G(b)
        if (ga < 0) == (gb < 0):
            raise ArithmeticError("no bracket")
        return _solve(G, a, b, ga, gb)


def _only_root_pos(F: Callable[[mp.mpf], mp.mpf], target: mp.mpf) -> mp.mpf:
    """The only x in [1e-100, 1e12] with F(x) = target (see `_only_root`), on a grid in log space
    with two points per decade."""
    lo, hi = -100 * mp.ln10, 12 * mp.ln10
    return mp.exp(_only_root(lambda t: F(mp.exp(t)) - target, lo, hi, 224))


def r_loggamma(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return require_mpf(mp.loggamma(x))


def r_gammasgn(x: mp.mpf) -> mp.mpf:
    if x > 0:
        return mp.mpf(1)
    return mp.mpf(-1) if int(mp.floor(-x)) % 2 == 0 else mp.mpf(1)


def r_lgam1p(x: mp.mpf) -> mp.mpf:
    # log(Gamma(1 + x)), with the Taylor series around 0, since 1 + x is inexact for tiny x
    if abs(x) < 0.5:
        with wdps(10):
            s, k, xk = -mp.euler * x, 2, x * x
            while True:
                t = (-1) ** k * mp.zeta(k) * xk / k
                s += t
                if abs(t) < mp.eps * abs(s):
                    return s
                k, xk = k + 1, xk * x
    with wdps(xd(x) + 30):
        return require_mpf(mp.loggamma(1 + x))


def r_polygamma(n: SupportsInt, x: mp.mpf) -> mp.mpf:
    with wdps(xd(x) + 10):
        return mp.polygamma(int(n), x)


def r_multigammaln(a: mp.mpf, d: SupportsInt) -> mp.mpf:
    d = int(d)
    with wdps(xd(a) + 10):
        return require_mpf(
            d * (d - 1) / 4 * mp.log(mp.pi)
            + mp.fsum(mp.loggamma(a - mp.mpf(j) / 2) for j in range(d))
        )


def r_ff(x: mp.mpf, m: mp.mpf) -> mp.mpf:
    with wdps(xd(x, m)):
        return mp.ff(x, m)


def r_stirling1(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    return mp.mpf(mp.stirling1(int(n), int(k), exact=True))


def r_stirling2(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    # exact, with integer arithmetic
    n, k = int(n), int(k)
    s = sum((-1) ** i * math.comb(k, i) * (k - i) ** n for i in range(k + 1))
    return mp.mpf(s // math.factorial(k))


def r_comb(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    return mp.mpf(math.comb(int(n), int(k)))


def r_comb_rep(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    # the rising factorial n (n + 1) ... (n + k - 1) / k!
    n, k = int(n), int(k)
    return mp.mpf(math.prod(range(n, n + k)) // math.factorial(k))


def r_partition(n: SupportsInt) -> mp.mpf:
    return mp.mpf(int(flint.fmpz(int(n)).partitions_p()))


def r_bell(n: SupportsInt) -> mp.mpf:
    return mp.mpf(int(flint.fmpz.bell_number(int(n))))


def r_catalan(n: SupportsInt) -> mp.mpf:
    n = int(n)
    return mp.mpf(math.comb(2 * n, n) // (n + 1))


def r_lucas(n: mp.mpf | int) -> mp.mpf:
    # L_n = 2 F_{n+1} - F_n
    return 2 * mp.fib(n + 1) - mp.fib(n)


def r_busy_beaver(n: SupportsInt) -> mp.mpf:
    # https://oeis.org/A060843, with BB(0) = 0
    return mp.mpf((0, 1, 6, 21, 107, 47_176_870)[int(n)])


def r_factorial(n: SupportsInt) -> mp.mpf:
    return mp.mpf(math.factorial(int(n)))


def r_hyperfactorial(n: SupportsInt) -> mp.mpf:
    return mp.mpf(math.prod(k**k for k in range(1, int(n) + 1)))


def r_multifactorial(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    return mp.mpf(math.prod(range(int(n), 0, -int(k))))


def r_superfactorial(n: SupportsInt) -> mp.mpf:
    return mp.mpf(math.prod(map(math.factorial, range(int(n) + 1))))


def r_erfi(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.erfi(x)


def _erfdiff_ball(a: flint.arb, b: flint.arb) -> flint.arb:
    if a >= 0.5 and b >= 0.5:
        return a.erfc() - b.erfc()
    if a <= -0.5 and b <= -0.5:
        return (-b).erfc() - (-a).erfc()
    return b.erf() - a.erf()


def r_erfdiff(a: mp.mpf, b: mp.mpf) -> mp.mpf:
    if a == b:
        return mp.mpf(0)
    return mp.mpf(_arb_ball(_erfdiff_ball, (a, b), mp.mp.prec))


def _erfdiff_ln_ball(a: flint.arb, b: flint.arb) -> flint.arb:
    a, b = min(a, b), max(a, b)
    if -a > b:
        a, b = -b, -a
    if a >= 1e20:
        # Bound erfc(a) by exp(-a^2)/(sqrt(pi)*a) times [1 - 1/(2*a^2), 1].
        # For distinct f64 endpoints, erfc(b)/erfc(a) <= exp(-(b^2-a^2)) << 1/a^2.
        square = a * a
        return -square - (flint.arb.pi().sqrt() * a).log() + flint.arb(0, 1) / square
    if b == flint.arb.pos_inf():
        if a == -b:
            return flint.arb(2).log()
        return (-a.erf()).log1p() if a <= 0.5 else a.erfc().log()
    if b >= 0.375 and (a <= 0 or a <= 0.5 and b - a >= 0.5):
        # Preserve the residual even if the difference rounds to one.
        return (-a.erf() - b.erfc()).log1p()
    return _erfdiff_ball(a, b).log()


def r_erfdiff_ln(a: mp.mpf, b: mp.mpf) -> mp.mpf:
    if a == b:
        return mp.ninf
    return mp.mpf(_arb_ball(_erfdiff_ln_ball, (a, b), mp.mp.prec))


def r_dawsn(x: mp.mpf) -> mp.mpf:
    if abs(x) > 100:
        # asymptotic series 1/(2x) sum (2k - 1)!! / (2x^2)^k; the terms decrease until k ~ x^2
        s, t, k = mp.mpf(0), 1 / (2 * x), 0
        while abs(t) > mp.eps * abs(s):
            s += t
            k += 1
            t *= (2 * k - 1) / (2 * x * x)
        return s
    with wdps(10):
        return require_mpf(mp.sqrt(mp.pi)) / 2 * mp.exp(-x * x) * mp.erfi(x)


def r_voigt_profile(x: mp.mpf, sigma: mp.mpf, gamma: mp.mpf) -> mp.mpf:
    # Re w(z) / (sigma sqrt(2 pi)), with z = (x + i gamma) / (sigma sqrt(2)) and the Faddeeva
    # function w(z) = exp(-z^2) erfc(-iz)
    with wdps(20):
        if sigma >= 0 and gamma > 10**40 * sigma and abs(x) <= 2 * gamma:
            # The Lorentzian limit here has a relative correction of order (sigma/gamma)^2.
            return gamma / (mp.pi * (x * x + gamma * gamma))
        z = mp.mpc(x, gamma) / (sigma * mp.sqrt(2))
        return mp.re(mp.exp(-z * z) * mp.erfc(-1j * z)) / (
            sigma * require_mpf(mp.sqrt(2 * mp.pi))
        )


def _log_ncdf_asym(x: mp.mpf) -> mp.mpf:
    """log(ncdf(x)) for x < -1e4, with the asymptotic series of the Mills ratio."""
    s, t, k = mp.mpf(0), mp.mpf(1), 0
    while abs(t) > mp.eps * abs(s):
        s += t
        k += 1
        t *= -(2 * k - 1) / (x * x)
    return require_mpf(-x * x / 2 - mp.log(-x) - mp.log(2 * mp.pi) / 2 + mp.log(s))


def r_ndtri_exp(y: mp.mpf) -> mp.mpf:
    with wdps(20):
        if y < -1e8:
            # exp(y) is too small for mpmath, so solve log(ncdf(x)) = y directly
            x0 = require_mpf(-mp.sqrt(-2 * y))
            return _invert(lambda x: _log_ncdf_asym(x) - y, x0, abs(x0) * mp.mpf(1e-3))
        if y < -require_mpf(mp.log(2)):
            return _ncdf_inv(mp.exp(y))
        return -_ncdf_inv(-mp.expm1(y))


def _owens_series(h: mp.mpf, a: mp.mpf) -> mp.mpf:
    """T(h, a) for 0 <= a <= 1 via Owen's series, at a precision that absorbs the cancellation."""
    H = h * h / 2
    if H > 2000:
        return mp.mpf(0)
    with mp.workdps(mp.mp.dps + int(H / 2.3) + 20):
        eH = mp.exp(-H)
        part, fac, tot, j, ap = mp.mpf(1), mp.mpf(1), mp.mpf(0), 0, a
        tol = mp.mpf(10) ** (-mp.mp.dps)
        while True:
            c = (1 - eH * part) / (2 * j + 1) * ap
            tot += c if j % 2 == 0 else -c
            if abs(c) < tol * abs(mp.atan(a) - tot) * mp.mpf(1e-5) or j > 200000:
                break
            j += 1
            fac *= H / j
            part += fac
            ap *= a * a
        return (mp.atan(a) - tot) / (2 * mp.pi)


def r_owens_t(h: mp.mpf, a: mp.mpf) -> mp.mpf:
    with wdps(20):
        h, sg, a = abs(h), mp.sign(a), abs(a)
        if a <= 1:
            return sg * _owens_series(h, a)
        # T(h, a) = (P(-h) + P(-ah)) / 2 - P(-h) P(-ah) - T(ah, 1/a), for a > 1
        rest = _owens_series(a * h, 1 / a)
        with wdps(40):
            q1, q2 = mp.ncdf(-h), mp.ncdf(-a * h)
            return sg * ((q1 + q2) / 2 - q1 * q2 - rest)


def _bvn(h: mp.mpf, k: mp.mpf, r: mp.mpf) -> mp.mpf:
    """P(X <= h, Y <= k) for a standard bivariate normal with correlation r, by quadrature of
    Sheppard's formula Phi(h) Phi(k) + 1/(2 pi) int_0^asin(r) exp(...) dt."""

    def f(t: mp.mpf) -> mp.mpf:
        c = mp.cos(t)
        return mp.exp(-(h * h + k * k - 2 * h * k * mp.sin(t)) / (2 * c * c))

    return mp.ncdf(h) * mp.ncdf(k) + mp.quad(f, [0, require_mpf(mp.asin(r))]) / (
        2 * mp.pi
    )


def _bvn_neg(h: mp.mpf, k: mp.mpf, r: mp.mpf) -> mp.mpf:
    """P(X <= h, Y <= k) for -1 < r < 0 and h + k < 0, without cancellation: P = 0 at r = -1,
    so by Plackett's identity P is the integral of the density phi2(h, k; s) over s in [-1, r].
    With a = (h + k)^2 / 4, b = (h - k)^2 / 4, and 1 / (1 + s) = w0 + t / a, w0 = 1 / (1 + r),
    this is int_0^inf exp(-t - a w0 - b w / (2 w - 1)) / (w sqrt(2 w - 1)) dt / (2 pi a).
    The integrand varies on the scale t ~ a w0, so this needs a w0 not too small."""
    a, b, w0 = (h + k) ** 2 / 4, (h - k) ** 2 / 4, 1 / (1 + r)
    e0 = b * w0 / (2 * w0 - 1)

    def f(t: mp.mpf) -> mp.mpf:
        w = w0 + t / a
        return mp.exp(e0 - t - b * w / (2 * w - 1)) / (
            w * require_mpf(mp.sqrt(2 * w - 1))
        )

    s = mp.quad(f, [0, 0.25, 1, 4, 16, 64, 256, mp.inf])
    return s * mp.exp(-a * w0 - e0) / (2 * mp.pi * a)


def r_bivariate_normal_cdf(h: mp.mpf, k: mp.mpf, r: mp.mpf) -> mp.mpf:
    # in the tail, the quadrature of Sheppard's formula below misses the peak at t = asin(r),
    # e.g. by 1e-7 for (-9.73, -4.44, -0.913)
    if -1 < r < 0 and h + k < 0 and (h + k) ** 2 > 4 * (1 + r):
        with wdps(10):
            return _bvn_neg(h, k, r)
    # the terms of Sheppard's formula cancel where the probability is tiny, so add digits
    # until the result is well above the cancellation error
    for extra in (30, 100, 300, 1000):
        with wdps(extra):
            p = _bvn(h, k, r)
            if p != 0 and abs(p) > mp.ncdf(h) * mp.ncdf(k) * mp.mpf(10) ** (20 - extra):
                return p
    return p


def r_trivariate_normal_cdf(
    h1: mp.mpf, h2: mp.mpf, h3: mp.mpf, r12: mp.mpf, r13: mp.mpf, r23: mp.mpf
) -> mp.mpf:
    # Plackett's identity: scale r12 and r13 by t in [0, 1]; then Phi3 is Phi(h1) Phi2(h2, h3)
    # plus the integral over t of r12 dPhi3/dr12 + r13 dPhi3/dr13, where dPhi3/dr_ij is the
    # bivariate normal density at (h_i, h_j) times a conditional univariate normal CDF.
    # The terms cancel where the probability is tiny, so add digits until the result converges.
    prev = None
    for extra in (20, 60, 150, 400):
        with wdps(extra):
            p = _tvn(h1, h2, h3, r12, r13, r23)
        if prev is not None and abs(p - prev) <= abs(p) * mp.mpf(10) ** (
            -mp.mp.dps - 5
        ):
            return p
        prev = p
    return p


def _tvn(
    h1: mp.mpf, h2: mp.mpf, h3: mp.mpf, r12: mp.mpf, r13: mp.mpf, r23: mp.mpf
) -> mp.mpf:
    """Plackett's identity for r_trivariate_normal_cdf, at the working precision."""

    def phi2(a: mp.mpf, b: mp.mpf, r: mp.mpf) -> mp.mpf:
        return mp.exp(-(a * a - 2 * r * a * b + b * b) / (2 * (1 - r * r))) / (
            2 * mp.pi * require_mpf(mp.sqrt(1 - r * r))
        )

    def cond(
        a: mp.mpf, b: mp.mpf, c: mp.mpf, rab: mp.mpf, rac: mp.mpf, rbc: mp.mpf
    ) -> mp.mpf:
        # P(Z <= c | X = a, Y = b), with the correlations of (X, Y), (X, Z), (Y, Z)
        b1 = (rac - rab * rbc) / (1 - rab * rab)
        b2 = (rbc - rab * rac) / (1 - rab * rab)
        s2 = 1 - rac * b1 - rbc * b2
        return mp.ncdf((c - b1 * a - b2 * b) / require_mpf(mp.sqrt(s2)))

    def f(t: mp.mpf) -> mp.mpf:
        p, q = t * r12, t * r13
        d12 = r12 * phi2(h1, h2, p) * cond(h1, h2, h3, p, q, r23)
        d13 = r13 * phi2(h1, h3, q) * cond(h1, h3, h2, q, p, r23)
        return d12 + d13

    return mp.ncdf(h1) * _bvn(h2, h3, r23) + mp.quad(f, [0, 1])


def r_nrdtrimn(p: mp.mpf, std: mp.mpf, x: mp.mpf) -> mp.mpf:
    with mp.workdps(400):
        return x - std * _ncdf_inv(p)


def r_nrdtrisd(mean: mp.mpf, p: mp.mpf, x: mp.mpf) -> mp.mpf:
    with mp.workdps(400):
        return (x - mean) / _ncdf_inv(p)


def r_cosm1(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return -2 * mp.sin(x / 2) ** 2


def r_powm1(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    return require_mpf(mp.powm1(x, y))


def _deg(x: mp.mpf) -> mp.mpf:
    """x mod 360 (exact, with the sign of x), divided by 180."""
    with wdps(xd(x)):
        return mp.sign(x) * mp.fmod(abs(x), 360) / 180


def r_sindg(x: mp.mpf) -> mp.mpf:
    return mp.sinpi(_deg(x))


def r_cosdg(x: mp.mpf) -> mp.mpf:
    return mp.cospi(_deg(x))


def r_tandg(x: mp.mpf) -> mp.mpf:
    t = _deg(x)
    return mp.sinpi(t) / mp.cospi(t)


def r_cotdg(x: mp.mpf) -> mp.mpf:
    t = _deg(x)
    return mp.cospi(t) / mp.sinpi(t)


def r_radian(d: mp.mpf, m: mp.mpf, s: mp.mpf) -> mp.mpf:
    return (d + m / 60 + s / 3600) * mp.pi / 180


def r_sinc(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.sinpi(x) / (mp.pi * x)


def r_diric(n: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(xd(n * x)):
        return mp.sin(n * x / 2) / (n * mp.sin(x / 2))


def r_agm(a: mp.mpf, b: mp.mpf) -> mp.mpf:
    return require_mpf(mp.agm(a, b))


def r_expit(x: mp.mpf) -> mp.mpf:
    return 1 / (1 + mp.exp(-x))


def r_logit(p: mp.mpf) -> mp.mpf:
    return require_mpf(mp.log(p) - mp.log1p(-p))


def r_log_expit(x: mp.mpf) -> mp.mpf:
    return require_mpf(-mp.log1p(mp.exp(-x)))


def r_exprel(x: mp.mpf) -> mp.mpf:
    return mp.expm1(x) / x if x else mp.mpf(1)


def r_log1mexp(x: mp.mpf) -> mp.mpf:
    # log1p(-exp(x)) for x < -log(2), where 1 - exp(x) can round to 1
    return require_mpf(
        mp.log1p(-mp.exp(x)) if x < -require_mpf(mp.log(2)) else mp.log(-mp.expm1(x))
    )


def r_log1pmx(x: mp.mpf) -> mp.mpf:
    if not x:
        return x
    if abs(x) < 1e-3:
        # the series -x^2/2 + x^3/3 - ..., since log1p(x) - x cancels
        s, k, xk = mp.mpf(0), 2, x * x
        while True:
            t = (-1) ** (k + 1) * xk / k
            s += t
            if abs(t) < mp.eps * abs(s):
                return s
            k, xk = k + 1, xk * x
    with wdps(10):
        return require_mpf(mp.log1p(x) - x)


def r_xlogy(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    return x * require_mpf(mp.log(y))


def r_xlog1py(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    return x * require_mpf(mp.log1p(y))


def c_xlogy(xr: mp.mpf, xi: mp.mpf, yr: mp.mpf, yi: mp.mpf) -> mp.mpc:
    """x ln(y), but 0 if x = 0, like SciPy (also for y = 0)."""
    x = mp.mpc(xr, xi)
    return x * mp.log(mp.mpc(yr, yi)) if x else mp.mpc(0)


def c_xlog1py(xr: mp.mpf, xi: mp.mpf, yr: mp.mpf, yi: mp.mpf) -> mp.mpc:
    """x ln(1 + y), but 0 if x = 0, like SciPy (also for y = -1)."""
    x = mp.mpc(xr, xi)
    return x * mp.log1p(mp.mpc(yr, yi)) if x else mp.mpc(0)


def r_softplus(x: mp.mpf) -> mp.mpf:
    return require_mpf(mp.log1p(mp.exp(x)))


def r_logaddexp(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    # max + log1p(exp(min - max)), since 1 + exp(min - max) can round to 1
    with wdps(20):
        return max(x, y) + require_mpf(mp.log1p(mp.exp(-abs(x - y))))


def r_logaddexp2(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(max(x, y) + mp.log1p(mp.power(2, -abs(x - y))) / mp.log(2))


def r_boxcox(x: mp.mpf, lmbda: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(mp.expm1(lmbda * mp.log(x)) / lmbda)


def r_boxcox1p(x: mp.mpf, lmbda: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(mp.expm1(lmbda * mp.log1p(x)) / lmbda)


def r_inv_boxcox(y: mp.mpf, lmbda: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(mp.exp(mp.log1p(lmbda * y) / lmbda))


def r_inv_boxcox1p(y: mp.mpf, lmbda: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(mp.expm1(mp.log1p(lmbda * y) / lmbda))


def r_entr(x: mp.mpf) -> mp.mpf:
    return -x * require_mpf(mp.log(x))


def r_rel_entr(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(x * (mp.log(x) - mp.log(y)))


def r_kl_div(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    with wdps(40):
        return require_mpf(x * (mp.log(x) - mp.log(y)) - x + y)


def r_huber(delta: mp.mpf, r: mp.mpf) -> mp.mpf:
    return r * r / 2 if abs(r) <= delta else delta * (abs(r) - delta / 2)


def r_pseudo_huber(delta: mp.mpf, r: mp.mpf) -> mp.mpf:
    return r * r / (require_mpf(mp.sqrt(1 + (r / delta) ** 2)) + 1)


def _sc(
    f: Callable[[mp.mpf | int, mp.mpf], Value], v: mp.mpf | int, x: mp.mpf
) -> mp.mpf:
    """I_v(x) e^-|x| or K_v(x) e^x, for f = mp.besseli or mp.besselk."""
    with wdps(xd(v, x)):
        return require_mpf(f(v, x)) * mp.exp(-abs(x) if f is mp.besseli else x)


def r_i0e(x: mp.mpf) -> mp.mpf:
    return _sc(mp.besseli, 0, x)


def r_i1e(x: mp.mpf) -> mp.mpf:
    return _sc(mp.besseli, 1, x)


def r_k0e(x: mp.mpf) -> mp.mpf:
    return _sc(mp.besselk, 0, x)


def r_k1e(x: mp.mpf) -> mp.mpf:
    return _sc(mp.besselk, 1, x)


def r_ie(v: mp.mpf | int, x: mp.mpf) -> mp.mpf:
    return _sc(mp.besseli, v, x)


def r_ke(v: mp.mpf | int, x: mp.mpf) -> mp.mpf:
    return _sc(mp.besselk, v, x)


@overload
def _bessel_diff(f: _Bessel, v: mp.mpf, x: mp.mpf, n: SupportsInt, c: int) -> Value: ...
@overload
def _bessel_diff(
    f: _Bessel, v: mp.mpf, x: mp.mpc, n: SupportsInt, c: int
) -> mp.mpc: ...
def _bessel_diff(f: _Bessel, v: mp.mpf, x: Value, n: SupportsInt, c: int) -> Value:
    """The n-th derivative c^n 2^-n sum_k c^k binom(n, k) f(v - n + 2k, x), DLMF 10.6.7 and
    10.29.5, with c = -1 for J, Y, and K, and c = 1 for I."""
    n = int(n)
    with wdps(10):
        s = mp.fsum(
            c**k * mp.binomial(n, k) * f(v - n + 2 * k, x) for k in range(n + 1)
        )
        return (s if f is not mp.besselk else (-1) ** n * s) / 2**n


def r_jvp(v: mp.mpf, x: mp.mpf, n: SupportsInt) -> RealRef:
    with wdps(xd(v, x)):
        return _osc(_bessel_diff(mp.besselj, v, x, n, -1), v, x)


def r_yvp(v: mp.mpf, x: mp.mpf, n: SupportsInt) -> RealRef:
    with wdps(xd(v, x)):
        return _osc(_bessel_diff(mp.bessely, v, x, n, -1), v, x)


def r_ivp(v: mp.mpf, x: mp.mpf, n: SupportsInt) -> mp.mpf:
    with wdps(xd(v, x)):
        return require_mpf(_bessel_diff(mp.besseli, v, x, n, 1))


def r_bessel_k_dv(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _arb("bessel_k_dv", v, x)


def _arb_bessel_k_dv(v: flint.arb, x: flint.arb) -> flint.arb:
    """The complex step Im K_{v+ih}(x) / h, whose relative error O(h^2) is negligible."""
    h = flint.arb(2) ** -150
    return flint.acb(x).bessel_k(flint.acb(v, h)).imag / h


def r_kvp(v: mp.mpf, x: mp.mpf, n: SupportsInt) -> mp.mpf:
    with wdps(xd(v, x)):
        return require_mpf(_bessel_diff(mp.besselk, v, x, n, 1))


def _iv_ratio(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    return require_mpf(mp.besseli(v, x) / mp.besseli(v - 1, x))


def r_iv_ratio(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(xd(v, x)):
        return _iv_ratio(v, x)


def r_iv_ratio_c(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(2 * xd(v, x)):
        return 1 - _iv_ratio(v, x)


def _iv_ratio_arb(v: flint.arb, x: flint.arb) -> flint.arb:
    return x.bessel_i(v, scaled=True) / x.bessel_i(v - 1, scaled=True)


def r_iv_ratioinv(v: mp.mpf, r: mp.mpf) -> mp.mpf:
    if r == 0:
        return mp.mpf(0)
    if v >= 20 and 15 / 16 <= r < 1:
        # Start near the large-x root. Mpmath's hypergeometric series can fail
        # to converge at large orders even with this closer starting point.
        x0 = (v - 0.5) / (1 - r)
        try:
            return _invert_pos(lambda x: _iv_ratio(v, x), r, x0)
        except NoConvergence:
            return _invert_pos(
                lambda x: mp.mpf(_arb_ball(_iv_ratio_arb, (v, x), mp.mp.prec)), r, x0
            )
    return _invert_pos(lambda x: _iv_ratio(v, x), r, v)


class _Bessel(Protocol):
    @overload
    def __call__(self, v: mp.mpf, z: mp.mpf, /) -> Value: ...
    @overload
    def __call__(self, v: mp.mpf, z: mp.mpc, /) -> mp.mpc: ...


def _sph_cyl(f: _Bessel, v: mp.mpf, z: Value) -> mp.mpc:
    match f:
        case mp.besselj:
            method = flint.acb.bessel_j
        case mp.bessely:
            method = flint.acb.bessel_y
        case mp.besseli:
            method = flint.acb.bessel_i
        case mp.besselk:
            method = flint.acb.bessel_k
        case _:
            raise KeyError(f)
    return _acb(lambda w: method(w, flint.arb(v)), z)


def _sph(
    f: _Bessel,
    n: mp.mpf,
    x: Value,
    derivative: bool = False,
    *,
    value: mp.mpc | None = None,
) -> Value:
    """sqrt(pi / (2x)) f(n + 1/2, x), or its derivative, as n/x f_n(x) - f_(n+1)(x) (or with
    +f_(n+1)(x) for i_n), DLMF 10.51.2 and 10.51.5, without cancellation for small x."""
    v = n + mp.mpf(1) / 2
    c = mp.sqrt(mp.pi / (2 * x))

    def acb_cyl(order: mp.mpf, z: Value) -> mp.mpc:
        return _sph_cyl(f, order, z)

    cyl = acb_cyl if n > 100 else f
    y = cyl(v, x) if value is None else value
    if derivative:
        return c * (n / x * y + (1 if f is mp.besseli else -1) * cyl(v + 1, x))
    return c * y


def _sph_osc(f: _Bessel, n: mp.mpf, x: mp.mpf, derivative: bool = False) -> Ref:
    if n > 100:
        return _csph(f, n, x, 0, derivative, True)
    with wdps(xd(n, x)):
        y = _sph(f, n, x, derivative)
        if x > n + 0.5:
            return y, require_mpf(mp.sqrt(mp.pi / (2 * x))) * _envelope(
                n + mp.mpf(1) / 2, x
            )
        return y


def r_sph_j(n: mp.mpf, x: mp.mpf) -> Ref:
    return _sph_osc(mp.besselj, n, x)


def r_sph_y(n: mp.mpf, x: mp.mpf) -> Ref:
    return _sph_osc(mp.bessely, n, x)


def r_sph_i(n: mp.mpf, x: mp.mpf) -> Value:
    with wdps(xd(n, x)):
        return _sph(mp.besseli, n, x)


def r_sph_k(n: mp.mpf, x: mp.mpf) -> Value:
    with wdps(xd(n, x)):
        return _sph(mp.besselk, n, x)


def r_sph_jp(n: mp.mpf, x: mp.mpf) -> Ref:
    return _sph_osc(mp.besselj, n, x, True)


def r_sph_yp(n: mp.mpf, x: mp.mpf) -> Ref:
    return _sph_osc(mp.bessely, n, x, True)


def r_sph_ip(n: mp.mpf, x: mp.mpf) -> Value:
    with wdps(xd(n, x)):
        return _sph(mp.besseli, n, x, True)


def r_sph_kp(n: mp.mpf, x: mp.mpf) -> Value:
    with wdps(xd(n, x)):
        return _sph(mp.besselk, n, x, True)


def _csph(
    f: _Bessel,
    n: mp.mpf,
    re: mp.mpf,
    im: mp.mpf | int,
    derivative: bool = False,
    osc: bool = False,
) -> Ref:
    """`_sph` at z = re + i im; if `osc`, with the scale of `_sph_osc` (with moduli) for
    |z| > n + 1/2."""
    extra = xd(n, re, im)
    if re and im:
        # Near an axis the small component can scale as min(|Re z|, |Im z|) / |z|.
        # Near zero the first contribution can also come from a power two degrees higher.
        lo, hi = sorted((abs(re), abs(im)))
        extra += int(
            require_mpf(mp.log10(hi / lo)) + max(0, -2 * require_mpf(mp.log10(hi)))
        )
    with wdps(extra):
        z = mp.mpc(re, im)
        # DLMF 10.27.6, 10.51.2: i_n(z) and its derivative have the moduli of
        # j_n(i z) and j'_n(i z). Differentiate the companion as well.
        if f is mp.besseli and abs(im) > n + 0.5:
            y = _sph(f, n, z, derivative)
            partner = _sph(mp.bessely, n, mp.mpc(-im, re), derivative)
            # DLMF 10.54: integrate |t|^d exp(|Re z|) |P_n(t)| / 2 on [-1,1].
            bound = mp.exp(abs(re)) / (1 + derivative)
            return y, min(bound, mp.hypot(abs(y), abs(partner)))
        if osc and abs(z) > n + 0.5:
            v = n + mp.mpf(1) / 2

            def evaluate(f: _Bessel) -> mp.mpc:
                return _sph_cyl(f, v, z) if n > 100 else f(v, z)

            j, yv = map(evaluate, (mp.besselj, mp.bessely))
            env = require_mpf(mp.sqrt(abs(j) ** 2 + abs(yv) ** 2))
            value = (j if f is mp.besselj else yv) if n > 100 else None
            y = _sph(f, n, z, derivative, value=value)
            return y, require_mpf(mp.sqrt(mp.pi / (2 * abs(z)))) * env
        return _sph(f, n, z, derivative)


def _riccati(f: _Bessel, n: mp.mpf, x: mp.mpf, derivative: bool = False) -> Ref:
    """x f_n(x) for the spherical Bessel function f_n of `_sph`, or its derivative
    x f_(n-1)(x) - n f_n(x) (DLMF 10.51.2), with the scale sqrt(pi x / 2) times the Bessel
    modulus for x > n + 1/2. Unlike (n + 1) f_n(x) - x f_(n+1)(x), this doesn't cancel for y_0 at
    small x."""
    with wdps(xd(n, x)):
        if derivative:
            y = x * _sph(f, n - 1, x) - n * _sph(f, n, x)
        else:
            y = x * _sph(f, n, x)
        v = n + mp.mpf(1) / 2
        return (
            (y, require_mpf(mp.sqrt(mp.pi * x / 2)) * _envelope(v, x)) if x > v else y
        )


def r_riccati_j(n: mp.mpf, x: mp.mpf) -> Ref:
    return _riccati(mp.besselj, n, x)


def r_riccati_y(n: mp.mpf, x: mp.mpf) -> Ref:
    return _riccati(mp.bessely, n, x)


def r_riccati_jp(n: mp.mpf, x: mp.mpf) -> Ref:
    return _riccati(mp.besselj, n, x, True)


def r_riccati_yp(n: mp.mpf, x: mp.mpf) -> Ref:
    return _riccati(mp.bessely, n, x, True)


def _lmbda(v: mp.mpf, x: mp.mpf, derivative: bool = False) -> RealRef:
    """The Jahnke-Emden function c J_v(x) with c = Gamma(v + 1) (2/x)^v, or its derivative
    -c J_(v+1)(x) (DLMF 10.6.6), with the scale c times the Bessel modulus where it oscillates."""
    with wdps(xd(v, x)):
        c = require_mpf(mp.gamma(v + 1) * (2 / x) ** v)
        u = v + 1 if derivative else v
        y = (-c if derivative else c) * require_mpf(mp.besselj(u, x))
        return (y, c * _envelope(u, x)) if x > u else y


def r_lmbda(v: mp.mpf, x: mp.mpf) -> RealRef:
    return _lmbda(v, x)


def r_lmbdap(v: mp.mpf, x: mp.mpf) -> RealRef:
    return _lmbda(v, x, True)


def _int_j0(f: Callable[[int, mp.mpf], Value], x: mp.mpf) -> mp.mpf:
    # int_0^x C_0(t) dt = x C_0(x) + pi x / 2 (C_1(x) H_0(x) - C_0(x) H_1(x)), DLMF 10.22.2
    with wdps(xd(x) + 10):
        c0, c1 = f(0, x), f(1, x)
        return require_mpf(
            x * c0 + mp.pi * x / 2 * (c1 * mp.struveh(0, x) - c0 * mp.struveh(1, x))
        )


def r_itj0(x: mp.mpf) -> mp.mpf:
    return _int_j0(mp.besselj, x)


def r_ity0(x: mp.mpf) -> mp.mpf:
    return _int_j0(mp.bessely, x)


def _osc_ity0(x: mp.mpf) -> RealRef:
    # Pair the tails (DLMF 10.22.41) only after both have an extremum.
    y = r_ity0(x)
    return (y, mp.hypot(y, 1 - r_itj0(x))) if x > mp.besseljzero(0, 1) else y


def r_it2j0(x: mp.mpf) -> mp.mpf:
    # int_0^x (1 - J_0(t)) / t dt = x^2/8 2F3(1, 1; 2, 2, 2; -x^2/4)
    with wdps(xd(x) + 10):
        return x * x / 8 * require_mpf(mp.hyper([1, 1], [2, 2, 2], -x * x / 4))


def r_it2y0(x: mp.mpf) -> RealRef:
    # int_x^inf Y_0(t) / t dt = pi/6 - G(x), where G is the antiderivative of Y_0(t) / t that
    # follows from the power series of Y_0 (DLMF 10.8.2), with L = log(x/2) + euler:
    #   G(x) = L^2/pi + 2/pi sum_k>=1 (-1)^k (x/2)^2k / k!^2 (L/(2k) - 1/(4k^2) - H_k/(2k)).
    # The terms grow to about e^x, so this needs about x log10(e) extra digits.
    with wdps(int(0.4343 * x) + 20):
        L = mp.log(x / 2) + mp.euler
        s, h, k, p = mp.mpf(0), mp.mpf(0), 1, mp.mpf(1)
        tol = mp.mpf(10) ** (-mp.mp.dps)
        while True:
            p *= (x / 2) ** 2 / (k * k)
            h += mp.mpf(1) / k
            t = (-1) ** k * p * (L / (2 * k) - mp.mpf(1) / (4 * k * k) - h / (2 * k))
            s += t
            if k > x and abs(t) < tol:
                y = mp.pi / 6 - L * L / mp.pi - 2 / mp.pi * s
                break
            k += 1
    # Companion tail int_x^inf J_0(t)/t dt (DLMF 10.22.39).
    if x <= mp.besseljzero(0, 1):
        return y
    return y, mp.hypot(y, require_mpf(r_it2j0(x) - L))


def r_iti0(x: mp.mpf) -> mp.mpf:
    # int_0^x I_0(t) dt = x 1F2(1/2; 1, 3/2; x^2/4)
    with wdps(xd(x) + 10):
        return x * mp.hyp1f2(0.5, 1, 1.5, x * x / 4)


def r_itk0(x: mp.mpf) -> mp.mpf:
    # int_0^x K_0(t) dt = x K_0(x) + pi x / 2 (K_1(x) L_0(x) + K_0(x) L_1(x)), DLMF 10.43.2
    with wdps(xd(x) + 10):
        k0, k1 = mp.besselk(0, x), mp.besselk(1, x)
        return require_mpf(
            x * k0 + mp.pi * x / 2 * (k1 * mp.struvel(0, x) + k0 * mp.struvel(1, x))
        )


def r_it2i0(x: mp.mpf) -> mp.mpf:
    # int_0^x (I_0(t) - 1) / t dt = x^2/8 2F3(1, 1; 2, 2, 2; x^2/4)
    with wdps(xd(x) + 10):
        return x * x / 8 * require_mpf(mp.hyper([1, 1], [2, 2, 2], x * x / 4))


def r_it2k0(x: mp.mpf) -> mp.mpf:
    # int_x^inf K_0(t) / t dt = pi^2/24 - G(x), where G is the antiderivative of K_0(t) / t that
    # follows from the power series of K_0 (DLMF 10.31.2), with L = log(x/2) + euler:
    #   G(x) = -L^2/2 - sum_k>=1 (x/2)^2k / k!^2 (L/(2k) - 1/(4k^2) - H_k/(2k)).
    # The terms grow to about e^x, and the result is about e^-x, so this needs about
    # 2x log10(e) extra digits.
    with wdps(int(0.8686 * x) + 20):
        L = require_mpf(mp.log(x / 2) + mp.euler)
        s, h, k, p = mp.mpf(0), mp.mpf(0), 1, mp.mpf(1)
        tol = mp.mpf(10) ** (-mp.mp.dps)
        while True:
            p *= (x / 2) ** 2 / (k * k)
            h += mp.mpf(1) / k
            t = p * (L / (2 * k) - mp.mpf(1) / (4 * k * k) - h / (2 * k))
            s += t
            if k > x and abs(t) < tol:
                return mp.pi**2 / 24 + L * L / 2 + s
            k += 1


def r_besselpoly(a: mp.mpf, lmbda: mp.mpf, v: mp.mpf) -> mp.mpf:
    # int_0^1 t^lambda J_v(2 a t) dt
    #   = a^v / ((lambda + v + 1) Gamma(v + 1)) 1F2(c; v + 1, c + 1; -a^2), c = (lambda + v + 1)/2
    with wdps(xd(a) * 2 + 10):
        c = (lmbda + v + 1) / 2
        return (
            require_mpf(a**v)
            / ((lmbda + v + 1) * mp.gamma(v + 1))
            * mp.hyp1f2(c, v + 1, c + 1, -a * a)
        )


# The a^(-3/2) endpoint wave dominates a^(-1-lambda) above this exponent (DLMF 10.17).
BESSELPOLY_CROSSOVER: Final = 0.5


def _osc_besselpoly(a: mp.mpf, lmbda: mp.mpf, v: mp.mpf) -> RealRef:
    # Use its phase rate in log(2a), but sample the integral itself, bounded
    # by 1/(lambda+1) since |J_v| <= 1 (DLMF 10.14).
    if lmbda <= BESSELPOLY_CROSSOVER or 2 * a <= v:
        return r_besselpoly(a, lmbda, v)
    return _wave(
        lambda z: r_besselpoly(z, lmbda, v),
        a,
        lambda z: 4 * z * z - v * v,
        lambda k: k / a,
    )


def r_itstruve0(x: mp.mpf) -> mp.mpf:
    # int_0^x H_0(t) dt = x^2/pi 2F3(1, 1; 3/2, 3/2, 2; -x^2/4)
    with wdps(xd(x) + 10):
        return x * x / mp.pi * require_mpf(mp.hyper([1, 1], [1.5, 1.5, 2], -x * x / 4))


def r_it2struve0(x: mp.mpf) -> mp.mpf:
    # int_x^inf H_0(t) / t dt = pi/2 - 2x/pi 2F3(1/2, 1; 3/2, 3/2, 3/2; -x^2/4)
    with wdps(xd(x) + 10):
        return mp.pi / 2 - 2 * x / mp.pi * require_mpf(
            mp.hyper([0.5, 1], [1.5, 1.5, 1.5], -x * x / 4)
        )


def r_itmodstruve0(x: mp.mpf) -> mp.mpf:
    # int_0^x L_0(t) dt = x^2/pi 2F3(1, 1; 3/2, 3/2, 2; x^2/4)
    with wdps(xd(x) + 10):
        return x * x / mp.pi * require_mpf(mp.hyper([1, 1], [1.5, 1.5, 2], x * x / 4))


def _kelvin(kind: int, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """ber, bei, ker, kei (kind 0 to 3), or their derivatives (kind 4 to 7), with the modulus of
    the complex function (e.g. |ber + i bei|) as scale."""
    f = _kelvin_pair(kind // 2, x)
    return f[kind % 2], mp.hypot(*f)


def _kelvin_pair(j: int, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """The real and imaginary parts of Be, Ke, Be', or Ke' (j = 0 to 3). Be is even.

    ker_v + i kei_v = (-i)^v K_v(x e^(i pi/4)) (DLMF 10.61.2), since mpmath's ker and kei are slow
    for large x: they work at up to 2600 digits for x = 1000."""
    s2 = require_mpf(mp.sqrt(2))
    # the sums of the order-1 functions cancel for small x, by up to a factor x^2
    with wdps(xd(x) + 2 * max(0, int(-require_mpf(mp.log10(abs(x)))))):
        a = abs(x)
        if j == 0:
            return mp.ber(0, a), mp.bei(0, a)
        if j == 1:
            k = mp.besselk(0, a * mp.expjpi(0.25))
            return k.real, k.imag
        if j == 2:  # ber'(x) = (ber_1(x) + bei_1(x)) / sqrt(2), DLMF 10.63.1
            b1, c1 = mp.ber(1, a), mp.bei(1, a)
            return mp.sign(x) * (b1 + c1) / s2, mp.sign(x) * (c1 - b1) / s2
        k = mp.besselk(1, a * mp.expjpi(0.25))
        b1, c1 = k.imag, -k.real
        return (b1 + c1) / s2, (c1 - b1) / s2


def _airy(
    x: mp.mpf, scaled: bool = False
) -> list[mp.mpf] | list[tuple[mp.mpf, mp.mpf]]:
    """Ai, Ai', Bi, Bi', with the scale sqrt(Ai^2 + Bi^2) (or of the derivatives) for x < 0."""
    with wdps(xd(x) + 10):
        ai, aip = mp.airyai(x), mp.airyai(x, derivative=1)
        bi, bip = mp.airybi(x), mp.airybi(x, derivative=1)
        if scaled and x > 0:
            z = require_mpf(2 * x * mp.sqrt(x) / 3)
            ai, aip, bi, bip = (
                ai * mp.exp(z),
                aip * mp.exp(z),
                bi * mp.exp(-z),
                bip * mp.exp(-z),
            )
        if x >= 0:
            return [ai, aip, bi, bip]
        s, sp = mp.hypot(ai, bi), mp.hypot(aip, bip)
        return [(ai, s), (aip, sp), (bi, s), (bip, sp)]


def _airy_int(x: mp.mpf) -> list[mp.mpf]:
    """int_0^x Ai(t), Bi(t), Ai(-t), and Bi(-t) dt. With Ai = c1 f - c2 g and
    Bi = sqrt(3) (c1 f + c2 g), DLMF 9.4.1-9.4.3, these follow from
    int_0^t f = t 1F2(1/3; 2/3, 4/3; t^3/9) and int_0^t g = t^2/2 1F2(2/3; 4/3, 5/3; t^3/9);
    mpmath's airyai(x, derivative=-1) does not converge for |x| >~ 300. For int_0^x Ai(t) dt,
    where the two terms cancel for large x, use mpmath for x <= 100, and otherwise
    1/3 - int_x^inf Ai(t) dt with int_x^inf Ai(t) dt ~ Ai(x) / sqrt(x) (< 1e-280)."""
    third = mp.mpf(1) / 3
    if x < 0:
        apt, bpt, ant, bnt = _airy_int(-x)
        return [-ant, -bnt, -apt, -bpt]
    with wdps(xd(x) + 20):
        c1 = 1 / (require_mpf(mp.cbrt(9)) * mp.gamma(2 * third))
        c2 = 1 / (require_mpf(mp.cbrt(3)) * mp.gamma(third))

        def fg(t: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
            z = t**3 / 9
            return c1 * t * mp.hyp1f2(
                third, 2 * third, 4 * third, z
            ), c2 * t * t / 2 * mp.hyp1f2(2 * third, 4 * third, 5 * third, z)

        f, g = fg(x)
        fn, gn = fg(-x)
        ai = (
            mp.airyai(x, derivative=-1)
            if x <= 100
            else third - mp.airyai(x) / require_mpf(mp.sqrt(x))
        )
        s = require_mpf(mp.sqrt(3))
        return [ai, s * (f + g), gn - fn, -s * (fn + gn)]


def _osc_airy_int(x: mp.mpf, i: int) -> RealRef:
    # DLMF 9.10: the negative-axis integrals tend to 2/3 and 0.
    values = _airy_int(x)
    y = values[i]
    # Both tails must have passed their first extremum.
    if i == 3 and x > -mp.airyaizero(1):
        return y, mp.hypot(values[2] - mp.mpf(2) / 3, y)
    # For x < 0, int_0^x Ai(t), Bi(t) dt mirror the two tails above with the opposite sign.
    if i == 1 and x < mp.airyaizero(1):
        return y, mp.hypot(values[0] + mp.mpf(2) / 3, y)
    return y


def r_pbdv(v: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    # D'_v(x) = x/2 D_v(x) - D_{v+1}(x), DLMF 12.8.3
    with wdps(20):
        d = mp.pcfd(v, x)
        return d, x / 2 * d - mp.pcfd(v + 1, x)


def r_pbvv(v: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    # V_v(x) is V(-v - 1/2, x) in DLMF notation
    with wdps(20):
        a = -v - mp.mpf(1) / 2
        return mp.pcfv(a, x), mp.diff(lambda t: mp.pcfv(a, t), x)


# Only the large-order domains use the cylinder modulus.
CYLINDER_LARGE_ORDER: Final = 20


def _cylinder(v: mp.mpf, x: mp.mpf, i: int, second: bool) -> RealRef:
    # DLMF 12.2, 12.8: D_v and Gamma(v+1) V(-v-1/2,x) are in quadrature.
    primary, partner = (r_pbvv, r_pbdv) if second else (r_pbdv, r_pbvv)
    y = primary(v, x)[i]
    if v < CYLINDER_LARGE_ORDER or x * x >= 4 * v + 2:
        return y
    gamma = mp.gamma(v + 1)
    return y, mp.hypot(y, partner(v, x)[i] * (1 / gamma if second else gamma))


def c_pbdn(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> tuple[mp.mpc, mp.mpc]:
    # D_n(z) and D'_n(z) = z/2 D_n(z) - D_{n+1}(z) (DLMF 12.8.3)
    with wdps(20 + xd(re, im)):
        z = mp.mpc(re, im)
        d = mp.pcfd(n, z)
        return d, z / 2 * d - mp.pcfd(n + 1, z)


def r_pbwa(a: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    if a <= 20:
        with wdps(20):
            return mp.pcfw(a, x), mp.diff(lambda t: mp.pcfw(a, t), x)
    # Kummer solutions with W(a, 0) and W'(a, 0) as coefficients (DLMF 12.14).
    # The solutions cancel near the positive-a turning point.
    with wdps(20 + 2 * int(a)):
        a0, a1 = mp.mpc(0.25, -a / 2), mp.mpc(0.75, -a / 2)
        ratio = mp.sqrt(abs(mp.gamma(a0) / mp.gamma(a1)))
        c0, c1 = mp.power(2, -0.75) * ratio, -mp.power(2, -0.25) / ratio
        z = mp.mpc(0, x * x / 2)
        y0, y1 = mp.hyp1f1(a0, 0.5, z), mp.hyp1f1(a1, 1.5, z)
        d0 = 2 * a0 * mp.hyp1f1(a0 + 1, 1.5, z)
        d1 = a1 / 1.5 * mp.hyp1f1(a1 + 1, 2.5, z)
        w = c0 * y0 + x * c1 * y1
        dw = c1 * y1 + mp.j * x * (c0 * d0 + x * c1 * d1 - w / 2)
        factor = mp.exp(-z / 2)
        return mp.re(factor * w), mp.re(factor * dw)


def _mathieu_matrix(
    odd: int, m: int, q: mp.mpf | float, n: int
) -> tuple[list[mp.mpf | float], list[mp.mpf | float], list[int]]:
    """The first `n` rows of the symmetric tridiagonal matrix of the recurrence relations of
    the Fourier coefficients (DLMF 28.4.5-8) of ce_m (or se_m, if `odd`), as its diagonal, its
    off-diagonal, and the harmonics. For ce_2j it is symmetrized with sqrt(2) A_0, so that the
    normalization (DLMF 28.4.9-12) is the 2-norm in each case."""
    h0 = m % 2 or 2 * odd
    harm = [h0 + 2 * k for k in range(n)]
    d: list[mp.mpf | float] = [h * h for h in harm]
    e = [q] * n
    if h0 == 0:
        e[0] = math.sqrt(2) * q if isinstance(q, float) else require_mpf(mp.sqrt(2)) * q
    elif h0 == 1:
        d[0] = 1 - q if odd else 1 + q
    return d, e, harm


def _mathieu_size(
    h0: int, lam: mp.mpf | float, q: float, tol: float, k0: int = 0
) -> int:
    """A number of rows after which the Fourier coefficients are smaller than `tol` times the
    one of index `k0` (or of the turning point, if later): beyond it, each is at most
    |q| / (h^2 - lam - |q|) times the previous one, for the harmonic h. The gap must exceed
    2 |q| + 1, since that of the row of `lam` itself is 0 up to rounding for q = 0."""
    q, k, tail = abs(q), 0, 1.0
    while tail > tol:
        gap = (h0 + 2 * k) ** 2 - lam - q
        if k > k0 and gap > 2 * q + 1:
            tail *= q / gap
        k += 1
    return k + 2


def _mathieu_bisect(
    d: Sequence[mp.mpf | float], e: Sequence[mp.mpf | float], i: int
) -> mp.mpf | float:
    """Eigenvalue `i` (from 0, ascending) of the symmetric tridiagonal matrix, in f64, by
    bisection on the number of negative pivots (a Sturm sequence)."""
    r = 2 * max(map(abs, e))
    lo, hi = min(d) - r, sorted(d)[i] + r
    while hi - lo > 1e-13 * max(abs(lo), abs(hi), 1.0):
        x = (lo + hi) / 2
        count, p = 0, 1.0
        for k, dk in enumerate(d):
            p = dk - x - (e[k - 1] ** 2 / p if k else 0.0)
            p = p or 1e-300
            count += p < 0
        if count > i:
            hi = x
        else:
            lo = x
    return (lo + hi) / 2


def _mathieu_ratios(
    lam: mp.mpf, d: Sequence[mp.mpf | float], e: Sequence[mp.mpf | float], p: int
) -> tuple[list[mp.mpf], mp.mpf]:
    """The solution x of the recurrence relations relative to x_p, by forward recurrence of
    x_(k-1) / x_k up to k = p and backward recurrence of x_(k+1) / x_k down to it (both stable
    if x_p is the largest), and the residual of row p, which is zero iff `lam` is an
    eigenvalue."""
    n = len(d)
    x = [mp.mpf(1)] * n
    s = r = mp.mpf(0)
    for k in range(p):
        s = e[k] / (lam - d[k] - (e[k - 1] * s if k else 0))
        x[k] = s
    for k in range(n - 1, p, -1):
        r = e[k - 1] / (lam - d[k] - e[k] * r)
        x[k] = r
    for k in range(p - 1, -1, -1):
        x[k] *= x[k + 1]
    for k in range(p + 1, n):
        x[k] *= x[k - 1]
    return x, lam - d[p] - (e[p - 1] * s if p else 0) - e[p] * r


def _mathieu_eig(
    odd: int, m: int, q: mp.mpf, k0: int = 0
) -> tuple[mp.mpf, list[tuple[int, mp.mpf]], int]:
    """The characteristic value a_m(q) (or b_m(q), if `odd`), the Fourier coefficients of ce_m
    (se_m) as (harmonic, coefficient) pairs, and the index of the largest one. Each coefficient
    is accurate to the working precision relative to itself, up to index `k0` at least.

    The f64 bisection only selects the eigenvalue; it is found with Newton's method on the
    residual g of `_mathieu_ratios`, whose derivative is the sum of x^2."""
    i = (m - odd) // 2
    qf = float(q)
    h0 = m % 2 or 2 * odd
    # the size of the f64 matrix, from an upper bound of the eigenvalue
    n = _mathieu_size(h0, (h0 + 2 * i) ** 2 + 4 * abs(qf), qf, 1e-20)
    lam0 = _mathieu_bisect(*_mathieu_matrix(odd, m, qf, n)[:2], i)
    tol = mp.mpf(10) ** -(mp.mp.dps - 5)
    n = _mathieu_size(h0, lam0, qf, float(tol) ** 2, k0)
    d, e, harm = _mathieu_matrix(odd, m, q, n)
    lam, p = mp.mpf(lam0), min(range(n), key=lambda k: abs(lam0 - d[k]))
    for _ in range(50):
        x, g = _mathieu_ratios(lam, d, e, p)
        pmax = max(range(n), key=lambda k: abs(x[k]))
        if pmax != p:
            p = pmax
            continue
        norm2 = mp.fsum(t * t for t in x)
        lam -= g / norm2
        if abs(g) <= tol * norm2 * abs(lam):
            break
    else:
        raise NoConvergence
    if abs(lam - lam0) > 1e-6 * max(abs(lam0), 1.0):
        raise NoConvergence
    # the sign of the first coefficient is that of q^i, by continuity in q from q = 0
    # (DLMF 28.4.13-16), as it is never zero for q != 0; for q > 0 it is positive, as in
    # specfun; for q = 0, only coefficient i is nonzero, and positive (cos(m z) or sin(m z))
    s = (
        mp.sign(x[0] if q else x[i])
        * (-1 if q < 0 and i % 2 else 1)
        / require_mpf(mp.sqrt(norm2))
    )
    c = [s * t for t in x]
    if h0 == 0:
        c[0] /= require_mpf(mp.sqrt(2))
    return lam, list(zip(harm, c, strict=True)), p


def _mathieu_cv(odd: int, m: SupportsInt, q: mp.mpf) -> mp.mpf:
    with wdps(15):
        return _mathieu_eig(odd, int(m), q)[0]


def r_mathieu_a(m: mp.mpf, q: mp.mpf) -> mp.mpf:
    return _mathieu_cv(0, m, q)


def r_mathieu_b(m: mp.mpf, q: mp.mpf) -> mp.mpf:
    return _mathieu_cv(1, m, q)


def _mathieu_coef(odd: int, m: SupportsInt, q: mp.mpf, k: SupportsInt) -> mp.mpf:
    with wdps(15):
        return _mathieu_eig(odd, int(m), q, int(k))[1][int(k)][1]


def r_mathieu_even_coef(m: mp.mpf, q: mp.mpf, k: mp.mpf) -> mp.mpf:
    return _mathieu_coef(0, m, q, k)


def r_mathieu_odd_coef(m: mp.mpf, q: mp.mpf, k: mp.mpf) -> mp.mpf:
    return _mathieu_coef(1, m, q, k)


def _mathieu_sum[RefT: RealRef](
    f: Callable[[], tuple[RefT, Sequence[Value], mp.mpf]],
) -> RefT:
    """The value of f() -> (value, terms, scale), where the value is the sum of the terms (each
    accurate to the working precision), with as many extra digits as the sum cancels relative
    to the scale, and so that the last terms are negligible."""
    extra = 15
    while True:
        with wdps(extra):
            y, terms, scale = f()
            lost = require_mpf(mp.log10(mp.fsum(map(abs, terms)) / scale))
            last = max(map(abs, terms[-3:])) / scale
            if lost + 15 <= extra and last < mp.mpf(10) ** -(mp.mp.dps - 10):
                return y
        extra = max(int(lost) + 25, extra + 20)
        if mp.mp.dps + extra > 300:
            raise NoConvergence


def _mathieu_angular(
    odd: int, m: SupportsInt, q: mp.mpf, z: mp.mpf, derivative: bool = False
) -> tuple[mp.mpf, mp.mpf]:
    """ce_m(z, q) (or se_m(z, q), if `odd`) or its derivative, as the Fourier series
    DLMF 28.4.1-4, with the scale sqrt(y^2 + y'^2 / w), or sqrt(w y^2 + y'^2) for the
    derivative, where w = max(|a - 2 q cos(2 z)|, 1) is the squared local frequency of
    y'' + (a - 2 q cos(2 z)) y = 0 (DLMF 28.2.1)."""

    def f() -> tuple[tuple[mp.mpf, mp.mpf], list[mp.mpf], mp.mpf]:
        lam, coef, _ = _mathieu_eig(odd, int(m), q)
        if odd:
            y = [c * mp.sin(h * z) for h, c in coef]
            dy = [h * c * mp.cos(h * z) for h, c in coef]
        else:
            y = [c * mp.cos(h * z) for h, c in coef]
            dy = [-h * c * mp.sin(h * z) for h, c in coef]
        w = max(abs(lam - 2 * q * mp.cos(2 * z)), 1)
        y1, dy1 = mp.fsum(y), mp.fsum(dy)
        scale = require_mpf(mp.sqrt(y1 * y1 + dy1 * dy1 / w))
        if derivative:
            scale = require_mpf(mp.sqrt(w)) * scale
            return (dy1, scale), dy, scale
        return (y1, scale), y, scale

    return _mathieu_sum(f)


def r_mathieu_cem(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(0, m, q, mp.radians(x))


def r_mathieu_cemp(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(0, m, q, mp.radians(x), True)


def r_mathieu_sem(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(1, m, q, mp.radians(x))


def r_mathieu_semp(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(1, m, q, mp.radians(x), True)


def r_mathieu_ce(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(0, m, q, x)


def r_mathieu_cep(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(0, m, q, x, True)


def r_mathieu_se(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(1, m, q, x)


def r_mathieu_sep(m: mp.mpf, q: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    return _mathieu_angular(1, m, q, x, True)


def _mathieu_bessel(
    f: Callable[[int, Value], Value], n: int, x: Value
) -> tuple[list[Value], list[Value]]:
    """f_k(x) for k = 0, ..., n and their derivatives, for f = J or Y, by recurrence in the
    stable direction: backward for J, forward for Y."""
    if f is mp.besselj:
        b = [f(n + 1, x), f(n, x)]
        for k in range(n, 0, -1):
            b.append(2 * k / x * b[-1] - b[-2])
        b.reverse()
    else:
        b = [f(k, x) for k in (0, 1)]
        for k in range(1, n + 1):
            b.append(2 * k / x * b[-1] - b[-2])
    return b, [-b[1]] + [(b[k - 1] - b[k + 1]) / 2 for k in range(1, n + 1)]


def _mathieu_radial(
    odd: int, kind: int, m: mp.mpf, q: mp.mpf, z: mp.mpf | int, derivative: bool = False
) -> RealRef:
    """Mc_m^(kind)(z, h) (or Ms_m^(kind)(z, h), if `odd`) with h = sqrt(q), or its derivative,
    as the series of Bessel function products DLMF 28.24.2-5, with s the index of the largest
    Fourier coefficient, so that the series doesn't cancel (unlike for s = 0, as in specfun).
    The scale, where the function oscillates (2 q cosh(2 z) > a), is the modulus of the first
    and second kind. At z < 0, where the series of the second kind cancels beyond the working
    precision, both kinds are reflected, so that they share the scale."""
    if z < 0:
        return _mathieu_radial_reflected(odd, kind, m, q, -z, derivative)

    def f() -> tuple[RealRef, list[Value], mp.mpf]:
        lam, coef, s = _mathieu_eig(odd, int(m), q)
        n, h0 = len(coef), coef[0][0]
        root = mp.sqrt(q)
        u1, u2 = root * mp.exp(-z), root * mp.exp(z)
        j1, dj1 = _mathieu_bessel(mp.besselj, n + s + h0, u1)

        def at(b: list[Value], k: int) -> Value:
            # J_(-k) = (-1)^k J_k, and so for Y and the derivatives
            return b[k] if k >= 0 else (-1) ** k * b[-k]

        def series(c2: list[Value], dc2: list[Value]) -> list[Value]:
            terms = []
            for k in range(n):
                t = 0
                for sign, v1, v2 in [
                    (1, k - s, k + s + h0),
                    (-1 if odd else 1, k + s + h0, k - s),
                ]:
                    if derivative:
                        t += sign * u2 * at(j1, v1) * at(dc2, v2)
                        t -= sign * u1 * at(dj1, v1) * at(c2, v2)
                    else:
                        t += sign * at(j1, v1) * at(c2, v2)
                t *= (-1) ** (k + (int(m) - odd) // 2) * coef[k][1] / coef[s][1]
                terms.append(t / 2 if h0 == s == 0 else t)
            return terms

        t1 = series(*_mathieu_bessel(mp.besselj, n + s + h0, u2))
        if q < 0:
            # only the first kind of an even m is real, up to rounding (DLMF 28.20.17-18)
            if kind != 1 or int(m) % 2:
                raise ValueError("complex Mathieu function for q < 0")
            y1 = mp.fsum(t1)
            return mp.re(y1), t1, abs(y1)
        t2 = series(*_mathieu_bessel(mp.bessely, n + s + h0, u2))
        y1, y2 = require_mpf(mp.fsum(t1)), require_mpf(mp.fsum(t2))
        y, terms = (y1, t1) if kind == 1 else (y2, t2)
        if 2 * q * mp.cosh(2 * z) > lam:
            scale = require_mpf(mp.sqrt(y1 * y1 + y2 * y2))
            return (y, scale), terms, scale
        return y, terms, abs(y)

    return _mathieu_sum(f)


def _mathieu_radial_reflected(
    odd: int, kind: int, m: mp.mpf, q: mp.mpf, z: mp.mpf | int, derivative: bool
) -> RealRef:
    """The first or second kind at -z for z > 0, or its derivative. The second kind at -z is
    alpha Mc_m^(1)(z, h) - Mc_m^(2)(z, h) (or alpha Ms_m^(1)(z, h) + Ms_m^(2)(z, h)), since the
    first kind is even (or odd) (DLMF 28.22.1-2) and the Wronskian of the two kinds is 2 / pi
    (DLMF 28.20.21), which at z = 0 gives alpha = pi Mc_m^(2)(0, h) Mc_m^(2)'(0, h)."""

    def radial(kind: int, z: mp.mpf | int, d: bool = derivative) -> RealRef:
        return _mathieu_radial(odd, kind, m, q, z, d)

    def value(y: RealRef) -> mp.mpf:
        return y[0] if isinstance(y, tuple) else y

    # d/dz f(-z) = -f'(-z)
    sign = -1 if derivative else 1
    parity = -1 if odd else 1
    first = radial(1, z)
    y1 = sign * parity * value(first)
    if kind == 1 and not isinstance(first, tuple):
        return y1
    alpha = mp.pi * value(radial(2, 0, False)) * value(radial(2, 0, True))
    y2 = sign * (alpha * value(first) - parity * value(radial(2, z)))
    if isinstance(first, tuple):
        return (y1 if kind == 1 else y2), mp.hypot(y1, y2)
    return y2


# mpmath and Arb don't have these. With kd = 1 for the prolate and -1 for the oblate ones, they are
# the functions of DLMF 30 with gamma^2 = kd c^2, in the normalization of Flammer, "Spheroidal
# Wave Functions" (1957), which SciPy uses.


class _Real(Protocol):
    def __float__(self) -> float: ...
    def __abs__(self) -> Self: ...
    def __neg__(self) -> Self: ...
    def __lt__(self, other: Self | float, /) -> bool: ...
    def __le__(self, other: Self | float, /) -> bool: ...
    def __gt__(self, other: Self | float, /) -> bool: ...
    def __ge__(self, other: Self | float, /) -> bool: ...
    def __add__(self, other: Self | float, /) -> Self: ...
    def __radd__(self, other: float, /) -> Self: ...
    def __sub__(self, other: Self | float, /) -> Self: ...
    def __rsub__(self, other: float, /) -> Self: ...
    def __mul__(self, other: Self | float, /) -> Self: ...
    def __rmul__(self, other: float, /) -> Self: ...
    def __truediv__(self, other: Self | float, /) -> Self: ...
    def __rtruediv__(self, other: float, /) -> Self: ...
    def __pow__(self, other: int, /) -> Self: ...


class _Eps[RealT](Protocol):
    def __rmul__(self, other: int, /) -> RealT | float: ...


class _Context[RealT: _Real](Protocol):
    @property
    def dps(self) -> int: ...
    @property
    def eps(self) -> _Eps[RealT]: ...
    @property
    def mpf(self) -> Callable[[float], RealT]: ...
    @property
    def sqrt(self) -> Callable[[RealT], RealT | mp.mpc]: ...
    @property
    def fabs(self) -> Callable[[RealT], RealT]: ...


def _sw_rows[RealT: _Real](
    m: int, n: int, g2: RealT, L: int, ctx: _Context[RealT]
) -> list[tuple[RealT, RealT, RealT]]:
    """The rows (a, b, c) of the recurrence a e_(l-2) + (b - cv) e_l + c e_(l+2) = 0 of the
    coefficients e_l of P_l^m in the angular function (DLMF 30.8.1) with gamma^2 = g2, for
    l = n - 2 floor((n - m) / 2), ..., L: -A_k, B_k + gamma^2, and -C_k of DLMF 30.8.3 with
    l = n + 2k, since e_l = (-1)^k a_(n,k) and cv = lambda + gamma^2."""
    rows = []
    for l in range(m + (n - m) % 2, L + 1, 2):
        ll = l * (l + 1)
        a = g2 * ((l - m - 1) * (l - m)) / ((2 * l - 3) * (2 * l - 1))
        b = ll + g2 * (1 - ctx.mpf(2 * (ll - 1 + m * m)) / ((2 * l - 1) * (2 * l + 3)))
        c = g2 * ((l + m + 1) * (l + m + 2)) / ((2 * l + 3) * (2 * l + 5))
        rows.append((a, b, c))
    return rows


def _sw_pivots[RealT: _Real](
    rows: Iterable[tuple[RealT, RealT, RealT]], x: RealT
) -> Iterator[RealT | float]:
    """The pivots of the elimination of `rows` minus x from its first row on, which are its Sturm
    sequence."""
    q, c0 = 1, 0
    for a, b, c in rows:
        q = b - x - a * c0 / q or 1e-300
        yield q
        c0 = c


def _sw_count[RealT: _Real](
    rows: Iterable[tuple[RealT, RealT, RealT]], x: RealT
) -> int:
    """The number of eigenvalues below x of the tridiagonal matrix `rows`: the negative terms of
    its Sturm sequence."""
    return sum(q < 0 for q in _sw_pivots(rows, x))


def _sw_center(
    rows: Iterable[tuple[SupportsFloat, SupportsFloat, SupportsFloat]],
    cv: SupportsFloat,
) -> int:
    """The row where the eliminations from both ends leave the smallest residual, in f64. The
    coefficients for the eigenvalue near cv are largest around it, and Newton's method on that
    residual converges."""
    x = float(cv)
    f64_rows = [(float(a), float(b), float(c)) for a, b, c in rows]
    down = list(_sw_pivots(f64_rows, x))
    up = list(_sw_pivots([(c, b, a) for a, b, c in reversed(f64_rows)], x))[::-1]
    residuals = [
        abs(p + q - (b - x)) for p, q, (_, b, _) in zip(down, up, f64_rows, strict=True)
    ]
    return residuals.index(min(residuals))


def _sw_guess(
    rows: Iterable[tuple[SupportsFloat, SupportsFloat, SupportsFloat]], i: int
) -> float:
    """The eigenvalue of index i of the tridiagonal matrix `rows`, by bisection in f64."""
    f64_rows = [(float(a), float(b), float(c)) for a, b, c in rows]
    lo = min(b - abs(a) - abs(c) for a, b, c in f64_rows)
    hi = max(b + abs(a) + abs(c) for a, b, c in f64_rows)
    while True:
        x = (lo + hi) / 2
        if not lo < x < hi:
            return x
        if _sw_count(f64_rows, x) > i:
            hi = x
        else:
            lo = x


def _sw_coef[RealT: _Real](
    rows: Sequence[tuple[RealT, RealT, RealT]],
    i: int,
    cv: RealT,
    ctx: _Context[RealT],
) -> tuple[list[RealT], RealT]:
    """The coefficients e_l of `_sw_rows` with a 1 in row i, from the ratios e_l / e_(l+2) before
    it (upward) and e_l / e_(l-2) after it (downward), which are the stable directions if i is the
    `_sw_center`; and the Newton step f / f' of the residual f(cv) of row i, which is zero at an
    eigenvalue."""
    e = [ctx.mpf(1)] * len(rows)
    r = dr = 0  # the ratio, and its derivative w.r.t. cv
    for j in range(i):
        a, b, c = rows[j]
        d = b - cv + a * r
        r, dr = -c / d, c * (a * dr - 1) / d**2
        e[j] = r
    a = rows[i][0]
    f, df = rows[i][1] - cv + a * r, a * dr - 1
    r = dr = 0
    for j in range(len(rows) - 1, i, -1):
        a, b, c = rows[j]
        d = b - cv + c * r
        r, dr = -a / d, a * (c * dr - 1) / d**2
        e[j] = r
    c = rows[i][2]
    f, df = f + c * r, df + c * dr
    for j in range(i - 1, -1, -1):
        e[j] *= e[j + 1]
    for j in range(i + 1, len(rows)):
        e[j] *= e[j - 1]
    return e, f / df


def _sw_cv[RealT: _Real](
    m: int, n: int, g2: RealT, ctx: _Context[RealT]
) -> tuple[RealT, list[RealT], int]:
    """The characteristic value of SciPy, lambda_n^m(gamma^2) + gamma^2 of DLMF 30.3 with
    gamma^2 = g2, the coefficients e_l of `_sw_coef`, and their last degree L.

    The matrix of `_sw_rows` is similar to a symmetric one with a nonzero off-diagonal, so its
    eigenvalues are simple, and ordered like at gamma = 0, where they are l (l + 1). The
    truncation at L is doubled until e_L is negligible."""
    i = (n - m) // 2
    tol = ctx.mpf(10) ** -(ctx.dps + 10)
    # e_(l+2) / e_l ~ -g2 / (4 l^2) (DLMF 30.8.7), so e_L is of the order of (c e / (2 L))^L
    root = ctx.sqrt(ctx.fabs(g2))
    if isinstance(root, mp.mpc):
        raise NoConvergence
    k, c, cv = 4, float(root), None
    while (n + 2 * k) * math.log10((n + 2 * k) / (1.4 * (1 + c))) < (
        ctx.dps + 12 + 2 * m * math.log10(n + 2 * k)
    ):
        k += 1
    while True:
        L = n + 2 * k
        rows = _sw_rows(m, n, g2, L, ctx)
        if cv is None:
            cv = ctx.mpf(_sw_guess(rows, i))
        center = _sw_center(rows, cv)
        for _ in range(30):
            e, step = _sw_coef(rows, center, cv, ctx)
            cv -= step
            if ctx.fabs(step) <= 1000 * ctx.eps * max(1, ctx.fabs(cv)):
                break
        else:
            raise NoConvergence
        if ctx.fabs(e[-1]) * math.perm(L + m, 2 * m) <= tol * max(map(ctx.fabs, e)):
            break
        k *= 2
    root = ctx.sqrt(tol)
    if isinstance(root, mp.mpc):
        raise NoConvergence
    d = root * max(1, ctx.fabs(cv))
    if (_sw_count(rows, cv - d), _sw_count(rows, cv + d)) != (i, i + 1):
        raise NoConvergence
    return cv, e, L


def _sw_legendre(m: int, L: int, x: mp.mpf) -> list[mp.mpf]:
    """P_l^m(x) for l = 0, ..., L without the Condon-Shortley phase, by upward recurrence
    (DLMF 14.10.3)."""
    p = [mp.mpf(0)] * (L + 1)
    p[m] = mp.fac2(2 * m - 1) * require_mpf(mp.sqrt(1 - x * x)) ** m
    for l in range(m, L):
        p[l + 1] = ((2 * l + 1) * x * p[l] - (l + m) * p[l - 1]) / (l - m + 1)
    return p


def _sw_ang(
    m: SupportsInt, n: SupportsInt, c: mp.mpf, x: mp.mpf, kd: int
) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """The angular function of the first kind S_mn(c, x), its derivative, and the characteristic
    value. Normalized like in Flammer: S and P_n^m, or their derivatives if n - m is odd, are
    equal at x = 0. The extra digits are for the cancellation, which grows like e^c."""
    m, n = int(m), int(n)
    with wdps(10 + int(c) // 2):
        cv, e, L = _sw_cv(m, n, kd * c * c, mp.mp)
        ls = range(m + (n - m) % 2, L + 1, 2)
        p0, p = _sw_legendre(m, L, mp.mpf(0)), _sw_legendre(m, L, x)
        # the values at 0, or the derivatives (DLMF 14.10.5)
        at0 = [(l + m) * p0[l - 1] if (n - m) % 2 else p0[l] for l in ls]
        norm = at0[(n - m) // 2] / mp.fdot(e, at0)
        s = mp.fdot(e, [p[l] for l in ls])
        ds = mp.fdot(e, [(l + m) * p[l - 1] - l * x * p[l] for l in ls]) / (1 - x * x)
        return norm * s, norm * ds, cv


def _sw_angular(
    m: mp.mpf, n: mp.mpf, c: mp.mpf, x: mp.mpf, kd: int
) -> tuple[RealRef, RealRef]:
    """The angular function of the first kind S and its derivative. Where S oscillates, which
    is where q = cv - kd c^2 x^2 - m^2 / p > 0 in (p S')' + q S = 0 with p = 1 - x^2, their
    scales are A = sqrt(S^2 + p S'^2 / q), the envelope of S through its local extrema, and
    sqrt(q / p) A. A diverges at a turning point (q = 0), so q is at least (p q'^2)^(1/3),
    which it is at one Airy width from it."""
    s, ds, cv = _sw_ang(m, n, c, x, kd)
    p = 1 - x * x
    q = cv - kd * (c * x) ** 2 - m * m / p
    if q <= 0:
        return s, ds
    dq = -2 * x * (kd * c * c + (m / p) ** 2)
    q = max(q, require_mpf(mp.cbrt(p * dq * dq)))
    a = require_mpf(mp.sqrt(s * s + p * ds * ds / q))
    return (s, a), (ds, require_mpf(mp.sqrt(q / p)) * a)


def _sw_sph(kf: int, L: int, z: mp.mpf) -> list[mp.mpf]:
    """The spherical Bessel functions j_l(z) (kf = 1) or y_l(z) (kf = 2) for l = 0, ..., L + 1,
    by downward resp. upward recurrence (DLMF 10.51.1), the stable directions."""
    f = [mp.mpf(0)] * (L + 2)
    if kf == 1:
        s = require_mpf(mp.sqrt(mp.pi / (2 * z)))
        for l in (L + 1, L):
            f[l] = s * require_mpf(mp.besselj(l + 0.5, z))
        for l in range(L, 0, -1):
            f[l - 1] = (2 * l + 1) / z * f[l] - f[l + 1]
    else:
        f[0] = -mp.cos(z) / z
        f[1] = (f[0] - mp.sin(z)) / z
        for l in range(1, L + 1):
            f[l + 1] = (2 * l + 1) / z * f[l] - f[l - 1]
    return f


def _sw_series(
    kf: int, m: int, n: int, c: mp.mpf, x: mp.mpf, kd: int, e: list[mp.mpf], L: int
) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """The radial function of the first or second kind (kf) and its derivative, by the series
    of spherical Bessel functions DLMF 30.11.3 up to the degree L, with z = i x and
    gamma = -i c for the oblate one, as in Flammer; and the relative size of its last term. The
    series of the second kind only converges for x > 1."""
    z = c * x
    f = _sw_sph(kf, L, z)
    s = ds = norm = t = mp.mpf(0)
    for j, l in enumerate(range(m + (n - m) % 2, L + 1, 2)):
        w = e[j] * math.perm(l + m, 2 * m)
        norm += w
        w *= (-1) ** ((l - n) // 2)
        t = w * f[l]
        s += t
        ds += w * (l / z * f[l] - f[l + 1])  # DLMF 10.51.2
    pre = require_mpf((1 - kd / (x * x)) ** (mp.mpf(m) / 2) / norm)
    return pre * s, pre * (c * ds + m * kd / (x * (x * x - kd)) * s), abs(t / s)


def _sw_taylor(
    m: int,
    c: mp.mpf,
    kd: int,
    cv: mp.mpf,
    x0: mp.mpf,
    g0: mp.mpf,
    dg0: mp.mpf,
    x1: mp.mpf,
) -> tuple[mp.mpf, mp.mpf]:
    """Continue a solution g of p g'' + 2 (m + 1) x g' - (cv - m (m + 1) - c^2 x^2) g = 0 with
    p = x^2 - kd from x0 to x1 by its Taylor series at x0, which converges within the distance
    to the singularity (1, or +-i for kd = -1); returns g(x1) and g'(x1). The radial functions
    are p^(m/2) g."""
    h, a, c2 = x1 - x0, 2 * x0, c * c
    q, b, r = c2 * x0 * x0 + m * (m + 1) - cv, a * c2, -1 / (x0 * x0 - kd)
    u = [mp.mpf(0), mp.mpf(0), g0, dg0]  # u[k + 2] = the coefficient of (x - x0)^k
    g, dg, hk = g0 + dg0 * h, dg0, h  # hk = h^(k + 1)
    small, k = 0, 0
    while small < 5:
        t = (k + 1) * (k + m + 1) * a * u[k + 3] + (k * (k + 2 * m + 1) + q) * u[k + 2]
        t += b * u[k + 1] + c2 * u[k]
        u.append(r * t / ((k + 2) * (k + 1)))
        dt = (k + 2) * u[-1] * hk
        t = dt * h / (k + 2)
        g, dg, hk = g + t, dg + dt, hk * h
        # the last terms are negligible, by their binary exponents
        tiny = (
            mp.mag(dt) + mp.mag(h)
            < min(mp.mag(g), mp.mag(dg) + mp.mag(h)) - mp.mp.prec - 15
        )
        small = small + 1 if tiny else 0
        k += 1
    return g, dg


def _sw_rad(
    kf: int, m: SupportsInt, n: SupportsInt, c: mp.mpf, x: mp.mpf, kd: int
) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """The radial function of the first or second kind (kf), its derivative, and the
    characteristic value. The second kind for x < 2 is continued from its series at x = 2 with
    `_sw_taylor`, in steps of half the distance to the singularity. The extra digits are for the
    cancellation, which grows like e^c."""
    m, n = int(m), int(n)
    with wdps(10 + int(c) // 2):
        cv, e, L = _sw_cv(m, n, kd * c * c, mp.mp)
        if kf == 1:
            return *_sw_series(1, m, n, c, x, kd, e, L)[:2], cv
        x0 = max(x, mp.mpf(2))
        tol = mp.mpf(10) ** -(mp.mp.dps + 5)
        # the terms of the series decrease like x0^-l
        k = max(L - n, int((mp.mp.dps + 8) / require_mpf(mp.log10(x0)))) // 2
        while True:
            L = n + 2 * k
            rows = _sw_rows(m, n, kd * c * c, L, mp.mp)
            e, _ = _sw_coef(rows, _sw_center(rows, cv), cv, mp.mp)
            y, dy, last = _sw_series(2, m, n, c, x0, kd, e, L)
            if last <= tol:
                break
            k *= 2
        if x0 > x:
            pm = require_mpf((x0 * x0 - kd) ** (mp.mpf(m) / 2))
            g = y / pm
            dg = dy / pm - m * x0 * g / (x0 * x0 - kd)
            while x0 > x:
                rho = x0 - 1 if kd == 1 else require_mpf(mp.sqrt(x0 * x0 + 1))
                x1 = max(x, x0 - rho / 2)
                g, dg = _sw_taylor(m, c, kd, cv, x0, g, dg, x1)
                x0 = x1
            pm = require_mpf((x * x - kd) ** (mp.mpf(m) / 2))
            y, dy = pm * g, pm * (dg + m * x * g / (x * x - kd))
        return y, dy, cv


def _sw_radial(
    kf: int, m: mp.mpf, n: mp.mpf, c: mp.mpf, x: mp.mpf, kd: int
) -> tuple[RealRef, RealRef]:
    """The radial function of the first or second kind (kf) and its derivative; where they
    oscillate, with the modulus of the first and second kind as the scale."""
    y, dy, cv = _sw_rad(kf, m, n, c, x, kd)
    # the Bessel series of the other kind is singular at c x = 0
    if x == 0 or (c * x) ** 2 <= cv + kd * m * m / (x * x - kd):
        return y, dy
    with mp.workdps(20):
        z, dz, _ = _sw_rad(3 - kf, m, n, c, x, kd)
    return (y, mp.hypot(y, z)), (dy, mp.hypot(dy, dz))


def _sw_rad1(
    m: mp.mpf, n: mp.mpf, c: mp.mpf, x: mp.mpf, kd: int
) -> tuple[RealRef, RealRef]:
    return _sw_radial(1, m, n, c, x, kd)


def _sw_rad2(
    m: mp.mpf, n: mp.mpf, c: mp.mpf, x: mp.mpf, kd: int
) -> tuple[RealRef, RealRef]:
    return _sw_radial(2, m, n, c, x, kd)


def r_gen_harmonic(n: SupportsInt, a: mp.mpf) -> mp.mpf:
    n = int(n)
    with wdps(20):
        if n <= 10000:
            return require_mpf(mp.fsum(mp.mpf(k) ** -a for k in range(1, n + 1)))
        return mp.zeta(a) - r_hurwitz_zeta(a, mp.mpf(n + 1))


def r_normalized_gen_harmonic(
    j: SupportsInt, k: SupportsInt, n: SupportsInt, a: mp.mpf
) -> mp.mpf:
    with wdps(20):
        p = [require_mpf(mp.mpf(i) ** -a) for i in range(1, int(n) + 1)]
        return mp.fsum(p[int(j) - 1 : int(k)]) / mp.fsum(p)


def _harmonic_range(j: SupportsInt, k: SupportsInt, a: mp.mpf) -> flint.arb:
    s, lo, hi = flint.arb(a), flint.arb(int(j)), flint.arb(int(k) + 1)
    if a == 1:
        return hi.digamma() - lo.digamma()
    return s.zeta(lo) - s.zeta(hi)


def r_gen_harmonic_large(n: mp.mpf, a: mp.mpf) -> mp.mpf:
    with flint.ctx.workprec(192):
        return mp.mpf(_harmonic_range(1, n, a))


def r_normalized_gen_harmonic_large(
    j: mp.mpf, k: mp.mpf, n: mp.mpf, a: mp.mpf
) -> mp.mpf:
    with flint.ctx.workprec(192):
        return mp.mpf(_harmonic_range(j, k, a) / _harmonic_range(1, n, a))


def r_exp1(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return require_mpf(mp.e1(x))


def r_scaled_exp1(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return x * mp.exp(x) * require_mpf(mp.e1(x))


def r_expn_real(nu: mp.mpf, x: mp.mpf) -> mp.mpf:
    if x == 0:
        return 1 / (mp.mpf(nu) - 1) if nu > 1 else mp.inf
    return _arb("expn#real", nu, x)


def r_scaled_expn(nu: mp.mpf, x: mp.mpf) -> mp.mpf:
    if x == 0:
        if nu == 0:
            return mp.mpf(1)
        return mp.mpf(0) if nu > 0 else mp.inf
    return _arb("scaled_expn", nu, x)


def r_si(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.si(x)


def r_ci(x: mp.mpf) -> mp.mpf:
    # cephes returns Ci(|x|), the real part of Ci(x)
    with wdps(xd(x)):
        return require_mpf(mp.ci(abs(x)))


def _osc_ci(x: mp.mpf) -> RealRef:
    # DLMF 6.2.17-18: the real and imaginary parts of the exponential tail.
    y = r_ci(x)
    with wdps(xd(x)):
        return (y, mp.hypot(y, mp.si(abs(x)) - mp.pi / 2)) if abs(x) > mp.pi / 2 else y


def r_shi(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return mp.shi(x)


def r_chi(x: mp.mpf) -> mp.mpf:
    with wdps(xd(x)):
        return require_mpf(mp.chi(abs(x)))


def r_fresnel_s(x: mp.mpf) -> mp.mpf:
    with wdps(2 * xd(x)):
        return mp.fresnels(x)


def r_fresnel_c(x: mp.mpf) -> mp.mpf:
    with wdps(2 * xd(x)):
        return mp.fresnelc(x)


def r_gammaincinv(a: mp.mpf, p: mp.mpf) -> mp.mpf:
    return _invert_pos(lambda x: _gammainc_pq(a, x, False), p, a)


def r_gammainccinv(a: mp.mpf, q: mp.mpf) -> mp.mpf:
    return _invert_pos(lambda x: _gammainc_pq(a, x, True), q, a, decreasing=True)


def r_betaincinv(a: mp.mpf, b: mp.mpf, y: mp.mpf) -> mp.mpf:
    return _invert_unit(lambda x, z: _betainc(a, b, x, z), y, a / (a + b))


def r_betainccinv(a: mp.mpf, b: mp.mpf, y: mp.mpf) -> mp.mpf:
    return _invert_unit(
        lambda x, z: _betainc(b, a, z, x), y, a / (a + b), decreasing=True
    )


def r_ellipkm1(p: mp.mpf) -> mp.mpf:
    # K(1 - p) = pi / (2 agm(1, sqrt(p))), without the cancellation in 1 - p
    return mp.pi / (2 * require_mpf(mp.agm(1, require_mpf(mp.sqrt(p)))))


def _converged[*ArgsT](f: Callable[[*ArgsT], Value], *a: *ArgsT) -> mp.mpf:
    """f(*a), with extra digits until two precision levels agree; mpmath's Carlson integrals
    can lose many digits (or overflow) for arguments of very different magnitudes."""
    prev = None
    for extra in (10, 40, 100, 300, 800):
        with wdps(extra):
            y = require_mpf(f(*a))
        if (
            prev is not None
            and mp.isfinite(y)
            and abs(y - prev) <= abs(y) * mp.mpf(10) ** (-mp.mp.dps - 5)
        ):
            return y
        prev = y
    raise ArithmeticError("no convergence")


def r_elliprc(x: mp.mpf, y: mp.mpf) -> mp.mpf:
    return _converged(mp.elliprc, x, y)


def r_elliprd(x: mp.mpf, y: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _converged(mp.elliprd, x, y, z)


def r_elliprf(x: mp.mpf, y: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _converged(mp.elliprf, x, y, z)


def r_elliprg(x: mp.mpf, y: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _converged(mp.elliprg, x, y, z)


def r_elliprj(x: mp.mpf, y: mp.mpf, z: mp.mpf, p: mp.mpf) -> mp.mpf:
    return _converged(mp.elliprj, x, y, z, p)


def r_ellipcel(
    kc: mp.mpf | flint.arb,
    p: mp.mpf | flint.arb,
    a: mp.mpf | flint.arb,
    b: mp.mpf | flint.arb,
) -> tuple[mp.mpf, mp.mpf]:
    with flint.ctx.workprec(2 * mp.mp.prec):
        kc, p, a, b = map(flint.arb, (kc, p, a, b))
        y, z = sorted((kc * kc, flint.arb(1)))
        # DLMF 19.25.19 and 19.20.17 (principal value).
        rf = flint.acb.elliptic_rf(0, y, z).real
        q = z * (y - p) / (z - p) if p < 0 else p
        rj = flint.acb.elliptic_rj(0, y, z, q).real / 3
        if p < 0:
            rj = ((q - z) * rj - rf) / (z - p)
        first, second = a * (rf - p * rj), b * rj
        return mp.mpf(first + second), mp.mpf(abs(first) + abs(second))


def _ellipj(u: mp.mpf, m: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf, mp.mpf]:
    """sn, cn, dn, and the amplitude am(u | m): for m < 1, n pi + atan2(sn(u'), cn(u')), where
    u' = u - 2 n K(m) in [-K, K), so that sn(u') = (-1)^n sn(u) and cn(u') = (-1)^n cn(u) >= 0,
    and atan2(sn, cn) for m > 1."""
    with wdps(xd(u)):
        # complex with a zero imaginary part for m < 0
        sn, cn, dn = (mp.re(mp.ellipfun(k, u, m=m)) for k in ("sn", "cn", "dn"))
        if m == 1:
            return sn, cn, dn, require_mpf(mp.asin(mp.tanh(u)))
        # for m > 1, cn(u|m) = dn(u sqrt(m)|1/m) > 0 (DLMF 22.17.3), so |am| < pi / 2
        if m > 1:
            n = 0
        else:
            k = require_mpf(mp.ellipk(m))
            n = int(mp.floor((u + k) / (2 * k)))
        s = (-1) ** n
        return sn, cn, dn, n * mp.pi + mp.atan2(s * sn, s * cn)


def _osc_ellipj(u: mp.mpf, m: mp.mpf, i: int) -> RealRef:
    # DLMF 22.6.1: sn^2 + cn^2 = 1.
    y = _ellipj(u, m)[i]
    return (y, mp.mpf(1)) if i < 2 and m < 1 else y


def c_ellipj(re: mp.mpf, im: mp.mpf, m: mp.mpf, i: int) -> mp.mpf | mp.mpc:
    with wdps(xd(re, im)):
        u = mp.mpc(re, im)
        if i < 3:
            return mp.ellipfun(("sn", "cn", "dn")[i], u, m=m)
        if not (abs(re) <= 1 and abs(im) <= 1 and 0.05 <= m <= 0.95):
            raise ValueError("outside the validated amplitude domain")
        # exp(i am) = cn + i sn. The sampled rectangle stays on the principal branch.
        return -1j * mp.log(mp.ellipfun("cn", u, m=m) + 1j * mp.ellipfun("sn", u, m=m))


def r_hyp0f0(z: mp.mpf) -> mp.mpf:
    return mp.exp(z)


def r_hyp1f0(a: mp.mpf, z: mp.mpf | int) -> mp.mpf:
    if z == 1:
        return mp.mpf(0) if a < 0 else mp.inf if a > 0 else mp.mpf(1)
    with wdps(10):
        return require_mpf((1 - z) ** -a)


def _kummer_wave(
    f: Callable[[mp.mpf], mp.mpf], a: mp.mpf, b: mp.mpf, x: mp.mpf
) -> RealRef:
    # DLMF 13.2.1: t = log|x|, u = |x|^((b-1)/2) exp(-x/2) y.
    def frequency(z: mp.mpf) -> mp.mpf:
        return (mp.mpf(1) / 2 - a) * z - ((b - 1 - z) / 2) ** 2

    return _wave(f, x, frequency, lambda k: k / abs(x))


def _osc_hyp1f1(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> RealRef:
    if b == 0 or (a if x > 0 else b - a) >= 0:
        return r_hyp1f1(a, b, x)
    return _kummer_wave(lambda z: r_hyp1f1(a, b, z), a, b, x)


def r_hyp1f1(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    # For b < 0 the terms can dip far below the partial sum before growing again near n = -b,
    # where mpmath stops early, e.g. hyp1f1(2.5097844340670834, -424.1216104543897,
    # 127.87035219862966) is -1.635e24, but 0.516 at 80 digits. So add the depth of such a dip.
    extra = 20
    if b < 0 and b != int(b) and x != 0:
        logs, top, n = [0.0], 0.0, 0
        while n < 10**6:
            r = abs((a + n) * x / ((n + 1) * (b + n)))
            if r == 0 or (n > -b and r < 1 and b + n + 1 > abs(x)):
                break
            logs.append(logs[-1] + math.log10(r))
            n += 1
        peak = max(logs)
        last = max(i for i, v in enumerate(logs) if v > peak - mp.mp.dps - 20)
        for v in logs[: last + 1]:
            top = max(top, v)
            extra = max(extra, int(top - v) + 20)
    with wdps(extra):
        return mp.hyp1f1(a, b, x, maxterms=10**6)


def r_hypu(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(mp.hyperu(a, b, x))


def _hyp2f1_series(a: mp.mpf, b: mp.mpf, c: mp.mpf, z: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """The power series of hyp2f1 for |z| < 1 (in the working precision), and its largest term.

    For k > kmin, the term ratios z (a + k) / (k + 1) * (b + k) / (c + k) have factors of constant
    sign that tend monotonically to 1, so they are at most rho (below), which bounds the rest
    geometrically. Before that, e.g. for c < 0, the terms can be tiny before k = -c and huge after
    it."""
    s, t, top, k = mp.mpf(0), mp.mpf(1), mp.mpf(1), 0
    kmin = max(0, -a, -b, -c)
    while True:
        s += t
        top = max(top, abs(t))
        t *= (a + k) * (b + k) / ((c + k) * (k + 1)) * z
        k += 1
        if k > kmin:
            rho = abs(z) * max(1, (a + k) / (k + 1)) * max(1, (b + k) / (c + k))
            if rho < 1 and abs(t) * rho / (1 - rho) <= mp.eps * abs(s):
                return s + t, top
        if k > 10**6:
            raise NoConvergence


def _has_nonpos_int(*v: mp.mpf) -> bool:
    """Whether some v is zero or a negative integer."""
    return any(u == int(u) <= 0 for u in v)


HYP2F1_FAR_NEG_X: Final = LU(10, 1e8, -1)
HYP2F1_CUT_RE: Final = U(0.9, 2)
HYP2F1_CUT_IM: Final = LU(1e-15, 0.1, 0)


def _osc_hyp2f1(a: mp.mpf, b: mp.mpf, c: mp.mpf, x: mp.mpf) -> RealRef:
    # DLMF 18.5.7: Jacobi equation in 1-2x. Keep the original argument exact.
    if not 0 < x < 1 or a * b >= 0 or c == 0:
        return r_hyp2f1(a, b, c, x)
    t = 1 - 2 * x
    return _jacobi_wave(
        lambda z: r_hyp2f1(a, b, c, x + (t - z) / 2), -min(a, b), c - 1, a + b - c, t
    )


def r_hyp2f1(a: mp.mpf, b: mp.mpf, c: mp.mpf, x: mp.mpf) -> mp.mpf:
    # mpmath's hyp2f1 can be far off for large parameters (mpmath/mpmath#1216), so for x <= 0.95
    # sum the series directly (for x < 0 the series of the Pfaff transformation in x / (x - 1),
    # DLMF 15.8.1), with 20 more digits than it loses to cancellation, up to 300 digits. Use Arb
    # beyond that or for far-negative x.
    if x == 1:
        return _pfq_at_one(*_cancel((a, b), (c,)))
    if x <= -HYP2F1_FAR_NEG_X.lo and not _has_nonpos_int(a, b):
        value = _arb("hyp2f1", a, b, c, x)
        if not mp.isfinite(value):
            raise NoConvergence
        return value
    w = x / (x - 1) if x < 0 else x
    if w > 0.95 or _has_nonpos_int(a, b, c):
        with wdps(20):
            return require_mpf(mp.hyp2f1(a, b, c, x, maxterms=10**6))
    extra = 20
    while True:
        with wdps(extra):
            if x < 0:
                # (c - b exactly, since e.g. c - b + 1 can be tiny)
                s, top = _hyp2f1_series(a, mp.fsub(c, b, exact=True), c, x / (x - 1))
            else:
                s, top = _hyp2f1_series(a, b, c, x)
            if s != 0 and top / abs(s) < mp.mpf(10) ** (extra - 15):
                return s * mp.exp(-a * require_mpf(mp.log1p(-x))) if x < 0 else s
        extra = int(require_mpf(mp.log10(top / abs(s)))) + 20 if s != 0 else 2 * extra
        if mp.mp.dps + extra > 300:
            return _arb("hyp2f1", a, b, c, x)


# the most terms of `_pfq_series`; z = 1 - 2.2e-5 in the hyp3f2 domain needs about 5 million
PFQ_MAX_TERMS: Final = 10**7


def _pfq_series(
    a: Sequence[mp.mpf | int | flint.arb],
    b: Sequence[mp.mpf | int | flint.arb],
    z: mp.mpf | flint.arb,
) -> flint.arb:
    """The power series of pFq for p = q + 1 as an Arb ball, for |z| < 1 or a polynomial; `b`
    contains the 1 of n!.

    For k > kmin, the factors (a_i + k) / (b_i + k) of the term ratios are positive and tend
    monotonically to 1, so the ratios are at most rho (below), which bounds the rest
    geometrically."""
    kmin = max(0, *(-v for v in (*a, *b)))
    a, b = ([flint.arb(v) for v in sorted(p)] for p in (a, b))
    z, tol = flint.arb(z), flint.arb(2) ** (-mp.mp.prec - 10)
    s, t, k = flint.arb(0), flint.arb(1), 0
    while not t.is_zero():
        s += t
        t *= z * math.prod(v + k for v in a) / math.prod(v + k for v in b)
        k += 1
        if k > kmin:
            rho = abs(z) * math.prod(((x + k) / (y + k)).max(1) for x, y in zip(a, b))
            rest = abs(t) * rho / (1 - rho)
            # (the upper bound of |s|, so that this also ends if s has no accuracy left)
            if rho < 1 and rest <= tol * abs(s).upper():
                return s + t + flint.arb(0, rest.upper())
        if k > PFQ_MAX_TERMS:
            raise NoConvergence
    return s


# the terms of the tail of `_pfq_one_sum` that are small in a row before it stops
SMALL_STREAK: Final = 8
# the largest |a_i|, |b_j| of `_pfq_one_sum`, as sampled in `pfq_map.py` (|a_i|, |b_j| <= 100),
# since its tail is unchecked for larger ones
ONE_SUM_MAX: Final = 128


def _pfq_one_sum(
    a: Iterable[mp.mpf], b: Iterable[mp.mpf], excess: Fraction | int
) -> tuple[mp.mpf, mp.mpf]:
    """The sum of pFq(1) for p = q + 1 and the exact `excess` = sum(b) - sum(a) > 0, without a pole
    or a polynomial, in the working precision, and its largest term.

    The terms for k >= n (a few times the largest |a_i|, |b_j|) are K k^-e (1 + c_1 / k + ...),
    where e = excess + 1: the asymptotic series of the gamma functions in the terms
    (DLMF 5.11.1, 5.11.8 and 24.2.1) has coefficients of k^-m in the exponent of

        e_m = (-1)^(m+1) (sum_i B_(m+1)(a_i) - sum_j B_(m+1)(b_j)) / (m (m + 1)),

    and the terms sum to Hurwitz zeta functions (DLMF 25.11.1). The b_j include the 1 of n!."""
    a, b = [mp.mpf(v) for v in a], [mp.mpf(v) for v in b] + [mp.mpf(1)]
    q = flint.fmpq(excess.numerator, excess.denominator)
    n = max(64, int(32 * max(abs(v) for v in (*a, *b))))
    s, t, top = mp.mpf(0), mp.mpf(1), mp.mpf(1)
    for k in range(n):
        if k:
            t *= mp.fprod(v + (k - 1) for v in a) / mp.fprod(v + (k - 1) for v in b)
        s += t
        top = max(top, abs(t))
    scale = mp.fprod(mp.gamma(v) for v in b) / mp.fprod(mp.gamma(v) for v in a)
    # (each term gains at least 3 bits, with n above)
    terms = max(101, mp.mp.prec // 3)
    em = [
        (-1) ** (m + 1)
        * (
            sum(mp.bernpoly(m + 1, v) for v in a)
            - sum(mp.bernpoly(m + 1, v) for v in b)
        )
        / (m * (m + 1))
        for m in range(1, terms)
    ]
    # (the c_j, and the same with |e_m|, which bounds them and is not small by chance; the terms
    # are small for several j in a row, since the c_j of symmetric parameters vanish in streaks)
    c, cabs, small = [mp.mpf(1)], [mp.mpf(1)], 0
    for j in range(terms):
        if j:
            c.append(
                sum((m * em[m - 1] * c[j - m] for m in range(1, j + 1)), mp.mpf(0)) / j
            )
            cabs.append(
                sum(
                    (m * abs(em[m - 1]) * cabs[j - m] for m in range(1, j + 1)),
                    mp.mpf(0),
                )
                / j
            )
        # (Arb's, as mpmath's stops at an absolute tolerance, which `scale` amplifies)
        with flint.ctx.workprec(mp.mp.prec + 64):
            zeta = mp.mpf(flint.arb(flint.fmpq(1 + j) + q).zeta(n))
        s += scale * c[j] * zeta
        small = small + 1 if abs(scale * cabs[j] * zeta) <= mp.eps * top / 100 else 0
        if small == SMALL_STREAK:
            return s, top
    raise NoConvergence


def _cancel(
    a: Iterable[mp.mpf], b: Iterable[mp.mpf]
) -> tuple[list[mp.mpf], list[mp.mpf]]:
    """The parameters `a` and `b` without each a_i equal to a b_j, as in `hyppfq`."""
    a, b = list(a), list(b)
    for v in [*a]:
        if v in b:
            a.remove(v)
            b.remove(v)
    return a, b


def _pfq_at_one(a: Sequence[mp.mpf], b: Sequence[mp.mpf]) -> mp.mpf:
    """pFq(1) for p = q + 1 with cancelled parameters (`_cancel`), with the conventions of
    `hyppfq`, evaluated with all parameter arithmetic exact."""
    # (the binary64 parameters and their integer offsets span this many bits)
    exps = [math.frexp(v)[1] for v in (*a, *b, 1) if v]
    with mp.workprec(mp.mp.prec + max(exps) - min(exps) + 64):
        y = _pfq_at_one_exact(a, b)
    return +y


def _pfq_at_one_exact(a: Sequence[mp.mpf], b: Sequence[mp.mpf]) -> mp.mpf:
    """The body of `_pfq_at_one`.

    A b_j = -m is a pole, unless there is a polynomial of degree < m. Else it is the sum if it
    converges, which is if sum(b) > sum(a) (exactly), else the infinity of the sign of its terms,
    which is constant for k > -a_i, -b_j."""
    if any(
        _has_nonpos_int(v) and not any(_has_nonpos_int(u) and u > v for u in a)
        for v in b
    ):
        return mp.inf
    if _has_nonpos_int(*a):
        # (a polynomial, exactly)
        n = -int(max(v for v in a if _has_nonpos_int(v)))
        t, s = Fraction(1), Fraction(0)
        for k in range(n + 1):
            s += t
            num = Fraction(math.prod(_exact(v) + k for v in a))
            den = Fraction(math.prod(_exact(v) + k for v in (*b, 1)))
            t *= num / den
        return mp.mpf(s.numerator) / s.denominator
    if not b:
        return r_hyp1f0(a[0], 1)
    excess = sum(map(_exact, b)) - sum(map(_exact, a))
    if excess > 0:
        if len(a) == 2:
            # Gauss's formula (DLMF 15.4.20), with exact differences and no cancellation
            (a1, a2), (c,) = a, b
            with wdps(20):
                return (
                    mp.gamma(c)
                    * mp.gamma(mp.mpf(excess.numerator) / excess.denominator)
                    * mp.rgamma(mp.fsub(c, a1, exact=True))
                    * mp.rgamma(mp.fsub(c, a2, exact=True))
                )
        if max(abs(v) for v in (*a, *b)) > ONE_SUM_MAX:
            raise NoConvergence
        # (with the digits that its cancellation and a tiny excess lose, as in `r_hyp2f1`)
        extra = 20 + max(0, -math.floor(math.log10(excess)))
        while extra < 300:
            with wdps(extra):
                s, top = _pfq_one_sum(a, b, excess)
                if s != 0 and top / abs(s) < mp.mpf(10) ** (extra - 15):
                    return s
                extra = (
                    int(require_mpf(mp.log10(top / abs(s)))) + 20
                    if s != 0
                    else 2 * extra
                )
        raise NoConvergence
    kmin = math.floor(max(0, *(-v for v in (*a, *b)))) + 1
    negative = sum(v + k < 0 for k in range(kmin) for v in (*a, *b))
    return -mp.inf if negative % 2 else mp.inf


def r_hyppfq(*args: mp.mpf) -> mp.mpf:
    """pFq for p = q + 1, of a_1, ..., a_p, b_1, ..., b_q and z."""
    # mpmath's hyper can be far off for b < 0, like its hyp2f1 (mpmath/mpmath#1216), and Arb's
    # needs too many bits near |z| = 1, so sum the series directly, with more bits until it is
    # accurate. Only mpmath continues it to z <= -1, where it has to agree with itself at more
    # digits.
    p = len(args) // 2
    a, b, z = args[:p], args[p:-1], args[-1]
    if z == 1:
        return _pfq_at_one(*_cancel(a, b))
    if z <= -1 and not _has_nonpos_int(*a):
        return _converged(mp.hyper, a, b, z)
    prec = 2 * mp.mp.prec
    while prec <= 2**14:
        with flint.ctx.workprec(prec):
            y = _pfq_series(a, (*b, 1), z)
        if y.rel_accuracy_bits() >= mp.mp.prec:
            return mp.mpf(y)
        prec *= 2
    raise NoConvergence


def r_hyp2f2(a1: mp.mpf, a2: mp.mpf, b1: mp.mpf, b2: mp.mpf, z: mp.mpf) -> mp.mpf:
    # Arb sums the series with a rigorous error bound, with more bits where its terms cancel
    return _arb("hyp2f2", a1, a2, b1, b2, z)


def r_hyp1f2(a: mp.mpf, b1: mp.mpf, b2: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _arb("hyp1f2", a, b1, b2, z)


def r_hyp0f2(b1: mp.mpf, b2: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _arb("hyp0f2", b1, b2, z)


def r_hyp2f0(a1: mp.mpf, a2: mp.mpf, z: mp.mpf) -> mp.mpf:
    return _arb("hyp2f0", a1, a2, z)


def r_hyppfq_arb(name: str) -> RefFn:
    """The reference of the spec `name` of pFq for p <= q, as for `r_hyp2f2`."""
    return lambda *args: _arb(name, *args)


def _pfq_borel(a: Iterable[mp.mpf], b: Iterable[mp.mpf], z: mp.mpf) -> mp.mpf:
    """pFq for p > q + 1 and z < 0: the Borel sum of the divergent series (DLMF 16.18.1).

    A truncation heuristic: the series up to the first term past all a_i + n, b_j + n <= 0 that is
    below 10^(5 - dps) of its sum, or else, where the terms grow first, mpmath's meijerg. The
    caller's `_converged` cross-checks it across precisions.
    """
    a, b, z = [mp.mpf(v) for v in a], [mp.mpf(v) for v in b], mp.mpf(z)
    settled = max(0, *(math.ceil(-v) for v in (*a, *b)))
    s, t, k, tol = mp.mpf(0), mp.mpf(1), 0, mp.mpf(10) ** (5 - mp.mp.dps)
    while k <= settled + PFQ_MAX_TERMS:
        s += t
        u = t * z * mp.fprod(v + k for v in a) / mp.fprod(v + k for v in b) / (k + 1)
        k += 1
        if k > settled and abs(u) <= tol * abs(s):
            return s
        if k > settled and abs(u) >= abs(t):
            break
        t = u
    g = require_mpf(mp.meijerg([[1 - v for v in a], []], [[0], [1 - v for v in b]], -z))
    return g * mp.fprod(mp.gamma(v) for v in b) / mp.fprod(mp.gamma(v) for v in a)


def r_hyppfq_borel(p: int) -> RefFn:
    """The reference of pFq for p > q + 1 and z < 0, of a_1, ..., a_p, b_1, ..., b_q and z."""
    return lambda *args: _converged(_pfq_borel, args[:p], args[p:-1], args[-1])


def _poly(
    f: (
        Callable[[mp.mpf | float, mp.mpf | float], Value]
        | Callable[[mp.mpf | float, mp.mpf | float, mp.mpf | float], Value]
        | Callable[
            [mp.mpf | float, mp.mpf | float, mp.mpf | float, mp.mpf | float], Value
        ]
    ),
    *a: mp.mpf | float,
) -> mp.mpf:
    with wdps(xd(*a[:-1]) + 20):
        return require_mpf(f(*a))


def _wave(
    f: Callable[[mp.mpf], mp.mpf],
    x: mp.mpf,
    quadratic: Callable[[mp.mpf], mp.mpf],
    phase_rate: Callable[[mp.mpf], mp.mpf],
    *,
    lattice: bool = False,
) -> RealRef:
    """Estimate a crest near a zero from values a quarter period to either side.

    For u'' + K u = 0 the local phase rate in x is sqrt(K)/|dx/dt|. Require K
    to vary by less than K(x) over the quarter wave. For a quadratic the
    largest absolute change occurs at one of the endpoints. The recurrence case
    uses the same test on the squared separation of the characteristic roots.
    """
    y = f(x)
    k2 = quadratic(x)
    if k2 <= 0:
        return y
    radius = mp.pi / (2 * phase_rate(require_mpf(mp.sqrt(k2))))
    if lattice:
        radius = mp.nint(radius)
    left, right = x - radius, x + radius
    if max(abs(quadratic(left) - k2), abs(quadratic(right) - k2)) >= k2:
        return y
    # Take the smaller magnitude to exclude growth on just one side.
    # Keep the original reference even if a neighboring evaluation fails.
    try:
        amplitude = min(abs(f(left)), abs(f(right)))
    except NoConvergence, ValueError, ZeroDivisionError, OverflowError:
        return y
    return (y, amplitude) if mp.isfinite(amplitude) and amplitude > abs(y) else y


def _jacobi_wave(
    f: Callable[[mp.mpf], mp.mpf], n: mp.mpf, a: mp.mpf, b: mp.mpf, x: mp.mpf
) -> RealRef:
    # DLMF 18.8: t = atanh(x), u = sqrt((1-x)^a (1+x)^b) y.
    if n <= 0 or abs(x) >= 1:
        return f(x)
    s = (a + b) / 2
    coefficient = n * (n + a + b + 1) + s

    def frequency(z: mp.mpf) -> mp.mpf:
        return (1 - z * z) * coefficient - ((b - a) / 2 - s * z) ** 2

    return _wave(f, x, frequency, lambda k: k / (1 - x * x))


def _arb_jacobi(n: flint.arb, a: flint.arb, b: flint.arb, x: flint.arb) -> flint.arb:
    if n.is_integer():
        return x.jacobi_p(n, a, b)
    # DLMF 18.5.7 with the regularized 2F1, which is finite for every alpha
    y = ((1 - x) / 2).hypgeom_2f1(-n, n + a + b + 1, a + 1, regularized=True)
    return y * (n + a + 1).gamma() / (n + 1).gamma()


def _jacobi(n: mp.mpf, a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    # For a negative integer alpha, mpmath's jacobi perturbs the parameters without taking the
    # limit (wrong for a fractional n, NaN for some integer n). Arb has no value for a negative
    # integer n, so those stay with mpmath.
    if not _has_nonpos_int(a + 1) or _has_nonpos_int(n + 1):
        return _poly(mp.jacobi, n, a, b, x)
    with wdps(xd(n, a, b) + 20):
        return mp.mpf(_arb_ball(_arb_jacobi, (n, a, b, x), mp.mp.prec))


def r_jacobi(n: mp.mpf, a: mp.mpf, b: mp.mpf, x: mp.mpf) -> RealRef:
    return _jacobi_wave(lambda z: _jacobi(n, a, b, z), n, a, b, x)


def r_sh_jacobi(n: mp.mpf, a: mp.mpf, b: mp.mpf, x: mp.mpf) -> RealRef:
    return r_jacobi(n, a, b, 2 * x - 1)


def r_gengegenbauer(n: mp.mpf, p: mp.mpf, q: mp.mpf, x: mp.mpf) -> RealRef:
    with wdps(xd(n, p) + 20):
        y = r_jacobi(n, p - q, q - 1, 2 * x - 1)
        c = mp.binomial(2 * n + p - 1, n)
        return (y[0] / c, y[1] / abs(c)) if isinstance(y, tuple) else y / c


def r_gegenbauer(n: mp.mpf, a: mp.mpf, x: mp.mpf) -> RealRef:
    alpha = a - mp.mpf(1) / 2
    return _jacobi_wave(lambda z: _poly(mp.gegenbauer, n, a, z), n, alpha, alpha, x)


def r_chebyt(n: mp.mpf, x: mp.mpf) -> RealRef:
    # DLMF 18.5: cos(n theta) and sin((n+1) theta)/sin(theta).
    y = _poly(mp.chebyt, n, x)
    return (y, mp.mpf(1)) if n and abs(x) < 1 else y


def r_chebyu(n: mp.mpf, x: mp.mpf) -> RealRef:
    y = _poly(mp.chebyu, n, x)
    if n <= 0 or abs(x) >= 1:
        return y
    amplitude = 1 / require_mpf(mp.sqrt(1 - x * x))
    # DLMF 18.5.2: |sin((n+1)t)| <= (n+1)|sin(t)| for integer n >= 0.
    if n == int(n):
        return y, min(amplitude, n + 1)
    # For noninteger degree keep a quarter period clear of either pole.
    return (y, amplitude) if abs(x) < mp.cos(mp.pi / (2 * (n + 1))) else y


def r_chebyc(n: mp.mpf, x: mp.mpf) -> RealRef:
    y = r_chebyt(n, x / 2)
    return (2 * y[0], 2 * y[1]) if isinstance(y, tuple) else 2 * y


def r_chebys(n: mp.mpf, x: mp.mpf) -> RealRef:
    return r_chebyu(n, x / 2)


def r_sh_chebyt(n: mp.mpf, x: mp.mpf) -> RealRef:
    return r_chebyt(n, 2 * x - 1)


def r_sh_chebyu(n: mp.mpf, x: mp.mpf) -> RealRef:
    return r_chebyu(n, 2 * x - 1)


def r_legendre(n: mp.mpf, x: mp.mpf) -> Ref:
    return _ferrers_p(_poly(mp.legendre, n, x), n, mp.mpf(0), x)


def r_sh_legendre(n: mp.mpf, x: mp.mpf) -> Ref:
    return r_legendre(n, 2 * x - 1)


def _arb_zernike_radial(n: flint.arb, m: flint.arb, rho: flint.arb) -> flint.arb:
    k = (n - m) / 2
    return (-1) ** k * rho**m * (1 - 2 * rho * rho).jacobi_p(k, m, 0)


def r_zernike_radial(n: mp.mpf, m: mp.mpf, rho: mp.mpf) -> tuple[mp.mpf, int]:
    return _arb("eval_zernike_radial", n, m, rho), 1


def r_genlaguerre(n: mp.mpf, a: mp.mpf, x: mp.mpf) -> RealRef:
    if n <= 0 or x <= 0:
        return _poly(mp.laguerre, n, a, x)
    return _kummer_wave(lambda z: _poly(mp.laguerre, n, a, z), -n, a + 1, x)


def r_laguerre(n: mp.mpf, x: mp.mpf) -> RealRef:
    return r_genlaguerre(n, mp.mpf(0), x)


def _cpoly(f: _AcbFn, *a: mp.mpf) -> mp.mpc:
    """Arb's f(z, *p) for the arguments (*p, re, im), with z = re + i im, since mpmath's hyp2f1
    can be wrong (mpmath#1216)."""
    *p, re, im = a
    with wdps(xd(*p) + 20):
        return _acb(f, mp.mpc(re, im), *p)


def _gengegenbauer(z: flint.acb, n: flint.acb, p: flint.acb, q: flint.acb) -> flint.acb:
    return (
        (2 * z - 1).jacobi_p(n, p - q, q - 1)
        * (n + 1).gamma()
        * (n + p).gamma()
        / (2 * n + p).gamma()
    )


def c_jacobi(n: mp.mpf, a: mp.mpf, b: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.jacobi_p, n, a, b, re, im)


def c_sh_jacobi(n: mp.mpf, a: mp.mpf, b: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(lambda z, n, a, b: (2 * z - 1).jacobi_p(n, a, b), n, a, b, re, im)


def c_gengegenbauer(n: mp.mpf, p: mp.mpf, q: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(_gengegenbauer, n, p, q, re, im)


def c_gegenbauer(n: mp.mpf, a: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.gegenbauer_c, n, a, re, im)


def c_chebyt(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.chebyshev_t, n, re, im)


def c_chebyu(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.chebyshev_u, n, re, im)


def c_chebyc(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(lambda z, n: 2 * (z / 2).chebyshev_t(n), n, re, im)


def c_chebys(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(lambda z, n: (z / 2).chebyshev_u(n), n, re, im)


def c_sh_chebyt(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(lambda z, n: (2 * z - 1).chebyshev_t(n), n, re, im)


def c_sh_chebyu(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(lambda z, n: (2 * z - 1).chebyshev_u(n), n, re, im)


def c_legendre(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.legendre_p, n, re, im)


def c_sh_legendre(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(lambda z, n: (2 * z - 1).legendre_p(n), n, re, im)


def c_genlaguerre(n: mp.mpf, a: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.laguerre_l, n, a, re, im)


def c_laguerre(n: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _cpoly(flint.acb.laguerre_l, n, re, im)


def _hermite(n: mp.mpf, x: mp.mpf, factor: mp.mpf) -> RealRef:
    # DLMF 18.8, 18.9: exp(-x^2/2) H_n has frequency squared 2n+1-x^2.
    def value(z: mp.mpf) -> mp.mpf:
        return factor * _poly(mp.hermite, n, z)

    if n <= 0:
        return value(x)
    return _wave(value, x, lambda z: 2 * n + 1 - z * z, lambda k: k)


def r_hermite_h(n: mp.mpf, x: mp.mpf) -> RealRef:
    return _hermite(n, x, mp.mpf(1))


def r_hermite_he(n: mp.mpf, x: mp.mpf) -> RealRef:
    with wdps(xd(n) + 20):
        return _hermite(n, x / require_mpf(mp.sqrt(2)), require_mpf(2 ** (-n / 2)))


def r_hahn_q(n: mp.mpf, big_n: mp.mpf, a: mp.mpf, b: mp.mpf, x: mp.mpf) -> RealRef:
    # DLMF 18.22: A y(x+1) + B y(x-1) = h y(x), h=A+B-n(n+a+b+1).
    # D=4AB-h² is quadratic. The phase per step, modulo alternating signs,
    # is atan2(sqrt(D), |h|). Stay on the same lattice as the input.
    def value(z: mp.mpf) -> mp.mpf:
        return _hahn(n, big_n, a, b, z)

    def coefficients(z: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
        forward = (z + a + 1) * (big_n - z)
        back = z * (big_n + b + 1 - z)
        h = forward + back - n * (n + a + b + 1)
        return 4 * forward * back - h * h, h

    if n == 0 or not 0 < x < big_n:
        return value(x)
    _, h = coefficients(x)
    return _wave(
        value,
        x,
        lambda z: coefficients(z)[0],
        lambda root: mp.atan2(root, abs(h)),
        lattice=True,
    )


def _hahn(
    n: SupportsInt,
    big_n: SupportsInt,
    a: SupportsFloat,
    b: SupportsFloat,
    x: mp.mpf,
) -> mp.mpf:
    """The terminating 3F2 sum (DLMF 18.20.5), in exact rational arithmetic."""
    a, b = (flint.fmpq(*float(v).as_integer_ratio()) for v in (a, b))
    num, den = x.as_integer_ratio()
    point = flint.fmpq(int(num), int(den))
    n, big_n = int(n), int(big_n)
    s = flint.fmpq(1)
    for k in reversed(range(n)):
        s = 1 + s * (k - n) * (n + a + b + 1 + k) * (k - point) / (
            (a + 1 + k) * (k - big_n) * (k + 1)
        )
    return mp.mpf(int(s.p)) / int(s.q)


def r_assoc_jacobi(n: mp.mpf, a: mp.mpf, b: mp.mpf, c: mp.mpf, x: mp.mpf) -> RealRef:
    # DLMF 18.30.3, 18.9.2. For the frozen degree recurrence the phase is
    # n acos(h(x)/(2 sqrt(AB))), with derivative -n h'(x)/sqrt(4AB-h²).
    def value(z: mp.mpf) -> mp.mpf:
        return _assoc_jacobi(n, a, b, c, z)

    if n == 0 or abs(x) >= 1:
        return value(x)
    m = n + c
    t = 2 * m + a + b
    forward = 2 * (m + 1) * (m + a + b + 1) * t
    back = 2 * (m + a) * (m + b) * (t + 2)
    slope = (t + 1) * t * (t + 2)
    if not slope:
        return value(x)

    def separation(z: mp.mpf) -> mp.mpf:
        h = slope * z + (t + 1) * (a * a - b * b)
        return 4 * forward * back - h * h if abs(z) < 1 else mp.mpf(0)

    return _wave(value, x, separation, lambda root: n * abs(slope) / root)


def _assoc_jacobi(
    n: SupportsInt,
    a: SupportsFloat,
    b: SupportsFloat,
    c: SupportsFloat,
    x: SupportsFloat,
) -> mp.mpf:
    """The terminating 4F3 sums of DLMF 18.30.5, in exact rational arithmetic."""
    a, b, c, x = (flint.fmpq(*float(v).as_integer_ratio()) for v in (a, b, c, x))
    n = int(n)
    s = a + b + 2 * c
    total = flint.fmpq(1)
    for ell in reversed(range(n)):
        f = flint.fmpq(1)
        for j in reversed(range(n - ell)):
            num = (ell - n + j) * (n + ell + s + 1 + j) * (b + c + j) * (c + j)
            den = (b + ell + c + 1 + j) * (ell + c + 1 + j) * (s + j) * (j + 1)
            f = 1 + f * num / den
        total = f + total * (ell - n) * (n + ell + s + 1) * (1 + x) / (
            2 * (c + 1 + ell) * (b + c + 1 + ell)
        )
    for j in range(n):
        total *= (s + 1 + j) * (b + c + 1 + j) / (-(a + b + c + 1 + j) * (j + 1))
    return mp.mpf(int(total.p)) / int(total.q)


def _legenp(n: mp.mpf, m: mp.mpf, x: mp.mpf) -> mp.mpf:
    """The Ferrers function P_n^m(x), with the Condon-Shortley phase, for integer m. For integer n
    and x < 0, use P_n^m(x) = (-1)^(n+m) P_n^m(-x), since mpmath may not converge near x = -1."""
    with wdps(xd(n) + 20):
        if x == 0 and (n + m) % 2 == 1:
            return mp.mpf(0)
        if x < 0 and n == int(n):
            return (-1) ** int(n + m) * require_mpf(mp.legenp(n, m, -x, type=2))
        return require_mpf(mp.legenp(n, m, x, type=2))


def _ferrers_p(
    y: Value,
    n: mp.mpf,
    m: mp.mpf,
    x: mp.mpf,
    factor: mp.mpf | int = 1,
) -> Ref:
    # DLMF 14.2, 14.15: in t = atanh(x), P'' + (n(n+1)(1-x^2)-m^2) P = 0.
    # Q has pi/2 times the amplitude. The azimuthal phase has unit modulus.
    k2 = n * (n + 1) * (1 - x * x) - m * m
    if k2 <= 0 or n <= abs(m):
        return y
    # Q vanishes by parity (DLMF 14.7.18). Its hypergeometric form may not converge.
    if x == 0 and (n + m) % 2 == 0:
        return y
    # For nonintegral degree avoid the logarithmic pole where |k'| >= k².
    if n != int(n) and abs(x) * (k2 + m * m) >= k2 * require_mpf(mp.sqrt(k2)):
        return y
    q = _legenq(n, m, x)
    amplitude = mp.hypot(abs(y), 2 * factor * abs(q) / mp.pi)
    if n == int(n):
        # DLMF 14.30.9 at coincident angles. The ±m terms have equal modulus.
        bound = mp.factorial(n + m) / mp.factorial(n - m)
        amplitude = min(
            amplitude, factor * require_mpf(mp.sqrt(bound / (2 if m else 1)))
        )
    return y, amplitude


def _normalization(n: mp.mpf, m: mp.mpf, spherical: bool) -> mp.mpf:
    c = (2 * n + 1) / 2 * mp.factorial(n - m) / mp.factorial(n + m)
    return require_mpf(mp.sqrt(c / (2 * mp.pi) if spherical else c))


def r_assoc_legendre_p(n: mp.mpf, m: mp.mpf, x: mp.mpf) -> Ref:
    return _ferrers_p(_legenp(n, m, x), n, m, x)


def r_assoc_legendre_p_norm(n: mp.mpf, m: mp.mpf, x: mp.mpf) -> Ref:
    with wdps(xd(n) + 20):
        c = _normalization(n, m, False)
        return _ferrers_p(c * _legenp(n, m, x), n, m, x, c)


def r_sph_legendre_p(n: mp.mpf, m: mp.mpf, theta: mp.mpf) -> Ref:
    with wdps(xd(n) + 20):
        x = mp.cos(theta)
        c = _normalization(n, m, True)
        return _ferrers_p(c * _legenp(n, m, x), n, m, x, c)


def r_pmv(m: mp.mpf, v: mp.mpf, x: mp.mpf) -> Ref:
    n = -v - 1 if v < -0.5 else v  # DLMF 14.9.5
    return _ferrers_p(_legenp(n, m, x), n, m, x)


def _legenq(n: mp.mpf, m: mp.mpf | int, x: mp.mpf) -> Value:
    """Q_n^m(x): the Ferrers function (mpmath type 2) for |x| < 1, and type 3 for x > 1. For
    integer n and x < 0, Q_n^m(x) = (-1)^(n+m+1) Q_n^m(-x) (DLMF 14.7.18), the real
    extension for x < -1 used by `lqn` and `lqmn`. Type 3 includes exp(i pi m)."""
    with wdps(xd(n) + 20):
        if x == 0 and (n + m) % 2 == 0:
            return mp.mpf(0)
        sign = 1
        if x < 0 and n == int(n):
            sign, x = (-1) ** int(n + m + 1), -x
        return sign * mp.legenq(n, m, x, type=2 if x < 1 else 3)


def _ferrers_q(n: mp.mpf, m: mp.mpf, x: mp.mpf, derivative: bool) -> Ref:
    q = (
        mp.diff(lambda t: _legenq(n, m, t.real), mp.mpc(x))
        if derivative
        else _legenq(n, m, x)
    )
    if n * (n + 1) * (1 - x * x) <= m * m:
        return q
    p = mp.diff(lambda t: _legenp(n, m, t), x) if derivative else _legenp(n, m, x)
    return q, mp.hypot(abs(q), mp.pi / 2 * p)


def c_legendre_p(
    n: SupportsInt, m: SupportsInt, re: mp.mpf, im: mp.mpf, scale: Value | int = 1
) -> mp.mpc:
    """The Ferrers function P_n^m(z) (Arb, mpmath type 2), continued off [-1, 1], times `scale`
    (in Arb, so that `_acb` resolves the scaled value)."""
    return _acb(
        lambda z, s: s * z.legendre_p(int(n), int(m), 2), mp.mpc(re, im), mp.mpc(scale)
    )


def c_assoc_legendre_p_norm(n: mp.mpf, m: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    with wdps(xd(n) + 20):
        c = (2 * n + 1) / 2 * mp.factorial(n - m) / mp.factorial(n + m)
        return c_legendre_p(n, m, re, im, mp.sqrt(c))


def c_sph_legendre_p(n: mp.mpf, m: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    """With sin(theta) for the sqrt(1 - z^2) of the Ferrers function at z = cos(theta), but for an
    odd order one factor is |sin(theta)|, as in xsf (not analytic in theta)."""
    with wdps(xd(n, re, im) + 20):
        t = mp.mpc(re, im)
        z, s = mp.cos(t), mp.sin(t)
        c = (2 * n + 1) / (4 * mp.pi) * mp.factorial(n - m) / mp.factorial(n + m)
        y = c_legendre_p(n, m, z.real, z.imag, mp.sqrt(c))
        y *= (s / mp.sqrt(1 - z * z)) ** abs(int(m))
        return y * abs(s) / s if m % 2 else y


def _clegenq(
    n: SupportsInt, m: SupportsInt, z: mp.mpc, derivative: bool = False
) -> mp.mpc:
    """Q_n^m like `lqn` and `lqmn` at z, or its derivative: the Ferrers function for |z| <= 1,
    else type 3, but with the principal sqrt(z^2 - 1) for (z + 1)^(m/2) (z - 1)^(m/2), which flips
    the sign for odd m and Re z < 0."""
    if z * z == 1:
        raise ValueError("singular at z = +-1")
    n, m = int(n), int(m)
    t, s = 2, 1
    if abs(z) > 1:
        t = 3
        s = mp.sign(mp.re(mp.sqrt(z * z - 1) / (mp.sqrt(z + 1) * mp.sqrt(z - 1))))

    def q(w: flint.acb) -> flint.acb:
        y = w.legendre_q(n, m, t)
        if not derivative:
            return y
        # DLMF 14.10.4, which both types satisfy
        return ((n - m + 1) * w.legendre_q(n + 1, m, t) - (n + 1) * w * y) / (w * w - 1)

    return s**m * _acb(q, z)


def c_legendre_q(n: mp.mpf, m: mp.mpf | int, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    with wdps(xd(n) + 20):
        return _clegenq(n, m, mp.mpc(re, im))


def c_legendre_qp(n: mp.mpf, m: mp.mpf | int, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    with wdps(xd(n) + 20):
        return _clegenq(n, m, mp.mpc(re, im), derivative=True)


def r_bdtr(k: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    if k >= n:
        return mp.mpf(1)
    return _betainc(n - k, k + 1, 1 - p, p)


def r_bdtrc(k: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    if k >= n:
        return mp.mpf(0)
    return _betainc(k + 1, n - k, p, 1 - p)


def r_bdtri(k: mp.mpf, n: mp.mpf, y: mp.mpf) -> mp.mpf:
    # p such that bdtr(k, n, p) = y
    return _invert_unit(
        lambda p, q: _betainc(n - k, k + 1, q, p), y, (k + 1) / (n + 1), True
    )


def r_bdtrik(y: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    # real k in [0, n] such that bdtr(k, n, p) = y, or 0 if y lies below bdtr(0, n, p)
    if y <= require_mpf((1 - p) ** n):
        return mp.mpf(0)
    return n * _invert_unit(lambda u, v: _betainc(n * v, n * u + 1, 1 - p, p), y, 0.5)


def r_bdtrin(k: mp.mpf, y: mp.mpf, p: mp.mpf) -> mp.mpf:
    # real n >= k such that bdtr(k, n, p) = y, found for n - k
    return k + _invert_pos(
        lambda nk: _betainc(nk, k + 1, 1 - p, p), y, 1, decreasing=True
    )


def r_btdtria(p: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    # a such that betainc(a, b, x) = p
    return _invert_pos(lambda a: _betainc(a, b, x, 1 - x), p, 1, decreasing=True)


def r_btdtrib(a: mp.mpf, p: mp.mpf, x: mp.mpf) -> mp.mpf:
    # b such that betainc(a, b, x) = p
    return _invert_pos(lambda b: _betainc(a, b, x, 1 - x), p, 1)


def r_nbdtr(k: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    return _betainc(n, k + 1, p, 1 - p)


def r_nbdtrc(k: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    return _betainc(k + 1, n, 1 - p, p)


def r_nbdtri(k: mp.mpf, n: mp.mpf, y: mp.mpf) -> mp.mpf:
    # p such that nbdtr(k, n, p) = y
    return _invert_unit(lambda p, q: _betainc(n, k + 1, p, q), y, n / (n + k + 1))


def r_nbdtrik(y: mp.mpf, n: mp.mpf, p: mp.mpf) -> mp.mpf:
    # real k >= 0 such that nbdtr(k, n, p) = y, or 0 if y lies below nbdtr(0, n, p)
    if y <= require_mpf(p**n):
        return mp.mpf(0)
    return _invert_pos(lambda k: _betainc(n, k + 1, p, 1 - p), y, 1)


def r_nbdtrin(k: mp.mpf, y: mp.mpf, p: mp.mpf) -> mp.mpf:
    # real n such that nbdtr(k, n, p) = y
    return _invert_pos(lambda n: _betainc(n, k + 1, p, 1 - p), y, 1, decreasing=True)


def r_pdtr(k: mp.mpf, m: mp.mpf) -> mp.mpf:
    return _gammainc_pq(k + 1, m, True)


def r_pdtrc(k: mp.mpf, m: mp.mpf) -> mp.mpf:
    return _gammainc_pq(k + 1, m, False)


def r_pdtri(k: mp.mpf, y: mp.mpf) -> mp.mpf:
    # m such that pdtr(k, m) = y
    return _invert_pos(
        lambda m: _gammainc_pq(k + 1, m, True), y, k + 1, decreasing=True
    )


def r_pdtrik(p: mp.mpf, m: mp.mpf) -> mp.mpf:
    # real k >= 0 such that pdtr(k, m) = p, or 0 if p lies below pdtr(0, m)
    if p <= mp.exp(-m):
        return mp.mpf(0)
    return _invert_pos(lambda k: _gammainc_pq(k + 1, m, True), p, m + 1)


def r_gdtr(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _gammainc_pq(b, a * x, False)


def r_gdtrc(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _gammainc_pq(b, a * x, True)


def r_gdtria(p: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    # a such that gdtr(a, b, x) = p
    return _invert_pos(lambda a: _gammainc_pq(b, a * x, False), p, b / x)


def r_gdtrib(a: mp.mpf, p: mp.mpf, x: mp.mpf) -> mp.mpf:
    # b such that gdtr(a, b, x) = p
    return _invert_pos(
        lambda b: _gammainc_pq(b, a * x, False), p, a * x, decreasing=True
    )


def r_gdtrix(a: mp.mpf, b: mp.mpf, p: mp.mpf) -> mp.mpf:
    # x such that gdtr(a, b, x) = p
    return _invert_pos(lambda x: _gammainc_pq(b, a * x, False), p, b / a)


def r_chdtr(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _gammainc_pq(v / 2, x / 2, False)


def r_chdtrc(v: mp.mpf, x: mp.mpf) -> mp.mpf:
    return _gammainc_pq(v / 2, x / 2, True)


def r_chdtri(v: mp.mpf, y: mp.mpf) -> mp.mpf:
    # x such that chdtrc(v, x) = y
    return _invert_pos(
        lambda x: _gammainc_pq(v / 2, x / 2, True), y, v, decreasing=True
    )


def r_chdtriv(p: mp.mpf, x: mp.mpf) -> mp.mpf:
    # v such that chdtr(v, x) = p
    return _invert_pos(
        lambda v: _gammainc_pq(v / 2, x / 2, False), p, x, decreasing=True
    )


def _chndtr_series(x: mp.mpf, v: mp.mpf, nc: mp.mpf) -> mp.mpf:
    """sum_j Pois(j; nc/2) P(v/2 + j, x/2) (A&S 26.4.25), from the largest Poisson weight both
    ways, with P(a, y) - P(a + 1, y) = y^a e^-y / Gamma(a + 1) (A&S 6.5.21)."""
    if x == 0:
        return mp.mpf(0)
    lam, y = mp.mpf(nc) / 2, mp.mpf(x) / 2
    j0 = int(lam)
    a0 = mp.mpf(v) / 2 + j0
    w0 = require_mpf(mp.exp(j0 * mp.log(lam) - lam - mp.loggamma(j0 + 1)))
    p0 = _gammainc_pq(a0, y, False)
    t0 = require_mpf(mp.exp(a0 * mp.log(y) - y - mp.loggamma(a0 + 1)))
    s, tol = w0 * p0, mp.eps / 2**10
    w, p, a, t, j = w0, p0, a0, t0, j0
    while j > 0:
        w, t, j, a = w * j / lam, t * a / y, j - 1, a - 1
        p += t
        s += w * p
        if w * p < tol * s:
            break
    w, p, a, t, j = w0, p0, a0, t0, j0
    while True:
        p -= t
        w, a, j = w * lam / (j + 1), a + 1, j + 1
        t *= y / a
        s += w * p
        if j > lam and w * p < tol * s:
            return s


def r_chndtr(x: mp.mpf, v: mp.mpf, nc: mp.mpf) -> mp.mpf:
    # the forward recurrence cancels, and the other way loses digits to the terms' exponents
    return _converged(_chndtr_series, x, v, nc)


def r_chndtri(p: mp.mpf, v: mp.mpf, nc: mp.mpf) -> mp.mpf:
    # x such that chndtr(x, v, nc) = p
    return _invert_pos(lambda x: _chndtr_series(x, v, nc), p, v + nc)


def r_chndtridf(x: mp.mpf, p: mp.mpf, nc: mp.mpf) -> mp.mpf:
    # v such that chndtr(x, v, nc) = p
    return _invert_pos(
        lambda v: _chndtr_series(x, v, nc), p, max(x - nc, 1), decreasing=True
    )


def r_chndtrinc(x: mp.mpf, v: mp.mpf, p: mp.mpf) -> mp.mpf:
    # nc such that chndtr(x, v, nc) = p
    return _invert_pos(
        lambda nc: _chndtr_series(x, v, nc), p, max(x - v, 1), decreasing=True
    )


def _ncfdtr_series(a: mp.mpf, b: mp.mpf, nc: mp.mpf, x: mp.mpf, k: int = 0) -> mp.mpf:
    """sum_j Pois(j + k; nc/2) I_y(a/2 + j, b/2) (A&S 26.6.20 if k = 0) with y = a x / (b + a x)
    and Pois(k; l) = e^-l l^k / Gamma(k + 1), from the largest Poisson weight both ways, with
    I_y(c, d) - I_y(c + 1, d) = y^c (1 - y)^d / (c B(c, d)) (A&S 26.5.16)."""
    a, b, x = mp.mpf(a), mp.mpf(b), mp.mpf(x)
    lam, y, z, d = mp.mpf(nc) / 2, a * x / (b + a * x), b / (b + a * x), b / 2
    j0 = int(lam)
    c0 = a / 2 + j0
    w0 = (
        require_mpf(mp.exp((j0 + k) * mp.log(lam) - lam - mp.loggamma(j0 + k + 1)))
        if lam
        else mp.mpf(1)
    )
    i0 = _betainc(c0, d, y, z)
    t0 = require_mpf(
        mp.exp(c0 * mp.log(y) + d * mp.log(z) - mp.log(c0) - mp.log(mp.beta(c0, d)))
    )
    s, tol = w0 * i0, mp.eps / 2**10
    w, i, c, t, j = w0, i0, c0, t0, j0
    while j > 0:
        t *= c / (y * (c + d - 1))
        w, j, c = w * (j + k) / lam, j - 1, c - 1
        i += t
        s += w * i
        if w * i < tol * s:
            break
    w, i, c, t, j = w0, i0, c0, t0, j0
    while True:
        i -= t
        t *= y * (c + d) / (c + 1)
        w, c, j = w * lam / (j + k + 1), c + 1, j + 1
        s += w * i
        if j > lam and w * i < tol * s:
            return s


def r_ncfdtr(a: mp.mpf, b: mp.mpf, nc: mp.mpf, x: mp.mpf) -> mp.mpf:
    if x == 0:
        return mp.mpf(0)
    if a == b == 2:
        # I_y(j + 1, 1) = y^(j + 1); sum the Poisson mixture in closed form.
        with wdps(10):
            den = 1 + x
            return (x / den) * mp.exp(-nc / (2 * den))
    return _converged(_ncfdtr_series, a, b, nc, x)


def r_ncfdtri(a: mp.mpf, b: mp.mpf, nc: mp.mpf, p: mp.mpf) -> mp.mpf:
    # x such that ncfdtr(a, b, nc, x) = p
    return _invert_pos(lambda x: _ncfdtr_series(a, b, nc, x), p, 1)


def r_fdtri(a: mp.mpf, b: mp.mpf, y: mp.mpf) -> mp.mpf:
    # x such that fdtr(a, b, x) = y
    return _invert_pos(lambda x: r_fdtr(a, b, x), y, 1)


def r_fdtridfd(a: mp.mpf, p: mp.mpf, x: mp.mpf) -> mp.mpf:
    # b such that fdtr(a, b, x) = p
    return _only_root_pos(lambda b: r_fdtr(a, b, x), p)


def r_ncfdtridfd(a: mp.mpf, p: mp.mpf, nc: mp.mpf, x: mp.mpf) -> mp.mpf:
    # b such that ncfdtr(a, b, nc, x) = p
    return _only_root_pos(lambda b: _ncfdtr_series(a, b, nc, x), p)


def r_ncfdtridfn(p: mp.mpf, b: mp.mpf, nc: mp.mpf, x: mp.mpf) -> mp.mpf:
    # a such that ncfdtr(a, b, nc, x) = p
    return _only_root_pos(lambda a: _ncfdtr_series(a, b, nc, x), p)


def r_ncfdtrinc(a: mp.mpf, b: mp.mpf, p: mp.mpf, x: mp.mpf) -> mp.mpf:
    # nc such that ncfdtr(a, b, nc, x) = p, which decreases in nc
    return _invert_pos(lambda nc: _ncfdtr_series(a, b, nc, x), p, 1, decreasing=True)


def _stdtr_tail(v: mp.mpf, t: mp.mpf) -> mp.mpf:
    """P(T <= -|t|) = I_x(v/2, 1/2) / 2, with x = v / (v + t^2)."""
    return _betainc(v / 2, mp.mpf(1) / 2, v / (v + t * t), t * t / (v + t * t)) / 2


def r_stdtr(v: mp.mpf, t: mp.mpf) -> mp.mpf:
    with wdps(xd(v, t)):
        tail = _stdtr_tail(v, t)
        return tail if t < 0 else 1 - tail


# more terms than the reference domains need by far, so a too slow series fails instead
_ARB_2F1_BETA_MAX_TERMS = 10**5


def _arb_2f1_beta(a: flint.arb, b: flint.arb, x: flint.arb) -> flint.arb:
    """2F1(a + b, 1; a + 1; x) for 0 <= x < 1, whose positive term ratios
    x (a + b + n) / (a + 1 + n) tend monotonically to x, so the larger of the next ratio and x
    bounds them all. NaN if x is not certainly below 1 or the series needs too many terms, which
    fails `_arb_ball`, so that it retries at a higher precision."""
    if not x < 1:
        return flint.arb("nan")
    s = term = flint.arb(1)
    tol = flint.arb(2) ** -flint.ctx.prec
    n = 0
    while n < _ARB_2F1_BETA_MAX_TERMS:
        term *= x * (a + b + n) / (a + 1 + n)
        s += term
        n += 1
        r = (x * (a + b + n) / (a + 1 + n)).max(x)
        if r < 1 and (rest := term * r / (1 - r)) < tol * s:
            return s + flint.arb(0, rest.upper())
    return flint.arb("nan")


def _arb_2f1_beta_terms(
    a: flint.arb, b: flint.arb, x: flint.arb, x1: flint.arb
) -> flint.arb:
    """About how many terms `_arb_2f1_beta(a, b, x)` sums, with x1 = 1 - x: up to the largest,
    where the ratios fall to 1, and then at most those of a geometric tail with ratio
    x <= e^-x1."""
    return ((x * b - x1 * a - 1).max(0) + flint.ctx.prec * flint.arb(2).log()) / x1


def _arb_ncfdtr_series(
    a: int | flint.arb,
    b: flint.arb,
    nc: flint.arb,
    x: flint.arb,
    k: float | flint.arb = 0,
) -> flint.arb:
    """`_ncfdtr_series` in Arb, summed down to j = 0, with a bound of the rest of the upward sum:
    past term j > lam - k - 1, the Poisson weights shrink by factors of at most
    r = lam / (j + k + 1) < 1, and I_y decreases. The ncfdtr references keep the mpmath series:
    at b >> a x, the terms of `_arb_2f1_beta` grow for about min(a x, b) / 2 steps."""
    a, k = flint.arb(a), flint.arb(k)
    lam, y, z, d = nc / 2, a * x / (b + a * x), b / (b + a * x), b / 2
    j0 = int(float(lam))
    c0 = a / 2 + j0
    w0 = ((j0 + k) * lam.log() - lam - (j0 + k + 1).lgamma()).exp() if lam != 0 else 1
    lbeta = c0.lgamma() + d.lgamma() - (c0 + d).lgamma()
    t0 = (c0 * y.log() + d * z.log() - c0.log() - lbeta).exp()
    # I_y(c, d) = t0 2F1(c + d, 1; c + 1; y) (DLMF 8.17.8) and 1 - I_z(d, c), whichever series
    # is shorter
    if _arb_2f1_beta_terms(c0, d, y, z) < _arb_2f1_beta_terms(d, c0, z, y):
        i0 = t0 * _arb_2f1_beta(c0, d, y)
    else:
        i0 = 1 - t0 * c0 / d * _arb_2f1_beta(d, c0, z)
    s = w0 * i0
    if not s.is_finite():
        # (fails `_arb_ball`, which retries at a higher precision)
        return s
    w, i, c, t, j = w0, i0, c0, t0, j0
    while j > 0:
        t *= c / (y * (c + d - 1))
        w, j, c = w * (j + k) / lam, j - 1, c - 1
        i += t
        s += w * i
    w, i, c, t, j = w0, i0, c0, t0, j0
    tol = flint.arb(2) ** -flint.ctx.prec
    while True:
        i -= t
        t *= y * (c + d) / (c + 1)
        w, c, j = w * lam / (j + k + 1), c + 1, j + 1
        s += w * i
        r = lam / (j + k + 1)
        # (relative to the upper bound of |s|, as s can be a ball that contains 0 when the
        # working precision does not suffice)
        if r < 1 and (rest := w * i * r / (1 - r)) < tol * s.abs_upper():
            return s + flint.arb(0, rest.upper())


def _arb_nctdtr(v: flint.arb, nc: flint.arb, t: flint.arb) -> flint.arb:
    """P(T <= t) = Phi(-nc) + (sgn(t) S_0 + sgn(nc) S_1/2) / 2, with
    S_k = sum_j Pois(j + k; nc^2/2) I_x(j + k + 1/2, v/2) and x = t^2 / (v + t^2), where S_0 is
    the noncentral F CDF of T^2."""
    phi = (nc / flint.arb(2).sqrt()).erfc() / 2
    if t == 0:
        return phi
    s = t.sgn() * _arb_ncfdtr_series(1, v, nc * nc, t * t)
    if nc != 0:
        s += nc.sgn() * _arb_ncfdtr_series(2, v, nc * nc, t * t / 2, 0.5)
    return phi + s / 2


def r_nctdtr(v: mp.mpf, nc: mp.mpf, t: mp.mpf) -> mp.mpf:
    # cancels if t < 0 < nc; the sums lose too many bits for the first level of `_arb_ball`, so
    # it starts at the second
    return mp.mpf(_arb_ball(_arb_nctdtr, (v, nc, t), mp.mp.prec, guard=mp.mp.prec))


def r_nctdtrit(v: mp.mpf, nc: mp.mpf, p: mp.mpf) -> mp.mpf:
    # in `asinh(t)`, since the tails can be as heavy as `|t|^-v`
    return mp.sinh(_invert(lambda s: r_nctdtr(v, nc, mp.sinh(s)) - p, mp.asinh(nc)))


def r_stdtridf(p: mp.mpf, t: mp.mpf) -> mp.mpf:
    # v such that stdtr(v, t) = p, via the tail P(T <= -|t|), which is p or 1 - p
    return _only_root_pos(lambda v: _stdtr_tail(v, t), p if t < 0 else 1 - p)


def r_nctdtridf(p: mp.mpf, nc: mp.mpf, t: mp.mpf) -> mp.mpf:
    # v such that nctdtr(v, nc, t) = p
    return _only_root_pos(lambda v: r_nctdtr(v, nc, t), p)


def r_nctdtrinc(v: mp.mpf, p: mp.mpf, t: mp.mpf) -> mp.mpf:
    # nc such that nctdtr(v, nc, t) = p, which decreases from 1 to 0 in nc
    return _invert(lambda nc: p - r_nctdtr(v, nc, t), t)


def r_stdtri(v: mp.mpf, p: mp.mpf) -> mp.mpf:
    if p == 0.5:
        return mp.mpf(0)
    q = min(p, 1 - p)
    t = _invert_pos(lambda t: _stdtr_tail(v, t), q, 1, decreasing=True)
    return -t if p < 0.5 else t


def r_tukeylambdacdf(x: mp.mpf, lmbda: mp.mpf) -> mp.mpf:
    # p such that the quantile function (p^lambda - (1 - p)^lambda) / lambda is x
    if lmbda == 0:
        return 1 / (1 + mp.exp(-x))
    if lmbda > 0 and abs(x) >= 1 / lmbda:
        return mp.mpf(1 if x > 0 else 0)
    return _invert_unit(lambda p, q: require_mpf((p**lmbda - q**lmbda) / lmbda), x, 0.5)


def r_von_mises_cdf(k: mp.mpf, x: mp.mpf) -> mp.mpf:
    # int_-pi^x exp(k (cos t - c)) dt exp(k (c - 1)) / (2 pi I_0(k) e^-k), with the maximum
    # c = cos(min(x, 0)) of the integrand factored out, since the tail can underflow the
    # absolute tolerance of the quadrature
    with wdps(10):
        c = mp.cos(min(x, 0))

        def f(t: mp.mpf) -> mp.mpf:
            return mp.exp(k * (mp.cos(t) - c))

        w = require_mpf(1 / mp.sqrt(k))
        pts = (
            [-mp.pi] + [t for t in (-10 * w, -w, 0, w, 10 * w) if -mp.pi < t < x] + [x]
        )
        return (
            mp.quad(f, pts)
            * mp.exp(k * (c - 1))
            / (2 * mp.pi * mp.besseli(0, k) * mp.exp(-k))
        )


def _geninvgauss_logpdf(x: mp.mpf, p: mp.mpf, b: mp.mpf) -> mp.mpf:
    return require_mpf(
        (p - 1) * mp.log(x) - mp.log(2 * mp.besselk(p, b)) - b * (x + 1 / x) / 2
    )


def r_geninvgauss_pdf(x: mp.mpf, p: mp.mpf, b: mp.mpf) -> mp.mpf:
    with wdps(xd(x, b)):
        return mp.exp(_geninvgauss_logpdf(x, p, b))


def r_geninvgauss_logpdf(x: mp.mpf, p: mp.mpf, b: mp.mpf) -> mp.mpf:
    with wdps(xd(x, b)):
        return _geninvgauss_logpdf(x, p, b)


def _genhyperbolic_logpdf(x: mp.mpf, p: mp.mpf, a: mp.mpf, b: mp.mpf) -> mp.mpf:
    g, s = mp.sqrt(a * a - b * b), mp.sqrt(1 + x * x)
    c = p / 2 * mp.log(g * g) - mp.log(mp.sqrt(2 * mp.pi)) - (p - 0.5) * mp.log(a)
    c -= mp.log(mp.besselk(p, g))
    return require_mpf(
        c + b * x + mp.log(mp.besselk(p - 0.5, a * s)) + (p - 0.5) * mp.log(s)
    )


def r_genhyperbolic_pdf(x: mp.mpf, p: mp.mpf, a: mp.mpf, b: mp.mpf) -> mp.mpf:
    with wdps(xd(x, a)):
        return mp.exp(_genhyperbolic_logpdf(x, p, a, b))


def r_genhyperbolic_logpdf(x: mp.mpf, p: mp.mpf, a: mp.mpf, b: mp.mpf) -> mp.mpf:
    with wdps(xd(x, a)):
        return _genhyperbolic_logpdf(x, p, a, b)


def r_cdf_cvm_inf(x: mp.mpf) -> mp.mpf:
    # Csorgo and Faraway (1996), eq. 1.2
    with wdps(10):
        s, k = mp.mpf(0), 0
        while True:
            y = (4 * k + 1) ** 2 / (16 * x)
            t = (
                mp.gamma(k + 0.5)
                / (mp.gamma(0.5) * mp.factorial(k))
                * require_mpf(mp.sqrt(4 * k + 1))
            )
            t *= mp.exp(-y) * require_mpf(mp.besselk(0.25, y))
            s += t
            if t < mp.eps * s:
                return s / (mp.pi * require_mpf(mp.sqrt(x)))
            k += 1


def _cvm_stride(m: int, n: int) -> int:
    """The distance between two atoms of U"""
    g = math.gcd(m, n)
    return g if ((m + n) // g) % 2 else 2 * g


@cache
def _cvm_rank_counts(m: int, n: int) -> tuple[int, int, list[int]]:
    """Count pooled paths by squared CDF gap, packing one exact count per digit."""
    s, stride = m + n, _cvm_stride(m, n)
    total = math.comb(s, m)
    size = (total.bit_length() + 7) // 8
    row = [1] + [0] * m
    for j in range(n + 1):
        for i in range(m + 1):
            # At each pooled rank, subtract the least square in the same residue class.
            d = n * i - m * j
            r = min(d % s, -d % s)
            shift = (d**2 - r**2) // (s * stride)
            row[i] = (row[i] + (row[i - 1] if i else 0)) << (8 * size * shift)
    poly = row[-1]
    raw = poly.to_bytes((poly.bit_length() + 7) // 8, "little")
    coeffs = (
        int.from_bytes(raw[j : j + size], "little") for j in range(0, len(raw), size)
    )
    counts = list(accumulate(coeffs, initial=0))
    assert counts[-1] == total
    # The last coefficient counts paths at the maximum U.
    return (m * n) ** 2 - (len(counts) - 2) * stride, stride, counts


def _cvm_operator(
    m: int, n: int, t: flint.arb, step: flint.arb, size: int
) -> flint.arb:
    """P(T <= t) from at least 10,000 observations per sample, for atoms at a distance of `step`.

    The transform E[exp(-sT)] is a power of the transfer operator for one more pooled rank k. Its
    variable i - mk / (m + n) is on a line in the complex plane where the operator decays, with
    `size` points. Its absolute error is about 2e-18 for 80 points and 40 times less per 16 more.
    """
    h, angle = flint.arb(0.09), flint.arb(0.75)
    pool, mean, pi = m + n, flint.arb(m) / (m + n), flint.arb.pi()
    # In the order of the discrete Fourier transform
    grid = [*range(size // 2), *range(-size // 2, 0)]
    # Adding and subtracting these rounds the entries to a fixed absolute precision, as products are
    # slow for entries of very different sizes.
    ones = flint.acb_mat(size, size, [flint.acb(1, 1)] * size**2)

    def transform(s: flint.acb) -> flint.acb:
        w = (2 * s).sqrt()
        turn = (w / abs(w)).sqrt()
        dx = (2 * pi * n * mean * abs((w / 2).tanh() / w) / size).sqrt() / turn
        steps = [flint.acb(0, 2) * pi * q / (size * dx) for q in grid]
        mgf = [
            mean * (p - p * mean).exp() + (1 - mean) * (-p * mean).exp() for p in steps
        ]
        kernel = flint.acb.dft(mgf, inverse=True)
        weights = [(-s * (i * dx) ** 2 / (m * n)).exp() for i in grid]
        entries = [weights[i] * kernel[i - j] for i in range(size) for j in range(size)]
        power = flint.acb_mat(size, size, entries)
        row = flint.acb_mat(size, 1, [i == 0 for i in grid])
        for bit in reversed(f"{pool:b}"):
            power = (power.mid() + ones).mid() - ones
            if bit == "1":
                row = (power * row).mid()
            power *= power
        return row[0, 0] / dx

    # Talbot's contour, without its constant factors
    dist = ((1 + (1 + 24 * t).sqrt()) / (4 * t)) ** 2 / 2
    scale = dist / (1 - angle.sin())
    total = flint.arb(0)
    for j in range(90):
        turn = flint.acb(angle, -h * (j + 0.5))
        s = scale * (1 - turn.sin())
        term = transform(s) * (s * t).exp() / (s * step / 2).sinh() * turn.cos()
        total += term.real
        if abs(term) < 1e-24 * abs(total):
            break
    # The probability of the end point without the weights
    ln_pmf = (
        _arb_binomln(flint.arb(pool), flint.arb(m))
        + m * mean.log()
        + n * (1 - mean).log()
    )
    return total * scale * h * step / (2 * pi * ln_pmf.exp())


def r_cvm_2samp(m: SupportsInt, n: SupportsInt, u: mp.mpf, sf: bool = False) -> mp.mpf:
    m, n = int(m), int(n)
    if m < 10_000:
        lo, stride, counts = _cvm_rank_counts(m, n)
        k = (math.floor(u) - lo) // stride + 1
        count = counts[min(max(k, 0), len(counts) - 1)]
        return mp.mpf(counts[-1] - count if sf else count) / counts[-1]
    p, pool, stride = m * n, m + n, _cvm_stride(m, n)
    k = int(u) - (int(u) - p**2) % stride
    with flint.ctx.workprec(128):
        # The cutoff is halfway between two atoms.
        t = flint.arb(6 * k + 3 * stride - p * (4 * p - 1)) / (6 * p * pool)
        # More points for the small upper tail
        size = 128 if sf and t > 1 else 80
        cdf = _cvm_operator(m, n, t, flint.arb(stride) / (p * pool), size)
        return mp.mpf(1 - cdf if sf else cdf)


def _cvm_psi1_mod(x: mp.mpf) -> mp.mpf:
    """psi_1(x) - V(x)/12 of Csorgo and Faraway (1996), eq. 1.10, like xsf's psi1_mod."""

    def g(y: mp.mpf) -> mp.mpf:
        z = y * y / 4
        b = mp.besselk(0.25, z) + mp.besselk(0.75, z)
        return require_mpf(mp.exp(-z) * (y / 2) ** 1.5 * b / mp.sqrt(mp.pi))

    def h(y: mp.mpf) -> mp.mpf:
        z = y * y / 4
        b = 2 * mp.besselk(0.25, z) + 3 * mp.besselk(0.75, z) - mp.besselk(1.25, z)
        return require_mpf(mp.exp(-z) * (y / 2) ** 2.5 * b / mp.sqrt(mp.pi))

    sx, y1, y2 = 2 * require_mpf(mp.sqrt(x)), require_mpf(x**0.75), require_mpf(x**1.25)
    s, k = mp.mpf(0), 0
    while True:
        m, g1 = 2 * k + 1, mp.gamma(k + 0.5)
        t = m * g1 * g((4 * k + 3) / sx) / (9 * y1)
        t += g1 * h((4 * k + 1) / sx) / (72 * y2)
        t += 2 * (m + 2) * mp.gamma(k + 1.5) * h((4 * k + 5) / sx) / (12 * y2)
        t += 7 * m * g1 * (g((4 * k + 1) / sx) + g((4 * k + 5) / sx)) / (144 * y1)
        t /= -mp.pi * mp.factorial(k)
        s += t
        if abs(t) <= mp.eps * abs(s):
            return s
        k += 1


def r_cdf_cvm(x: mp.mpf, n: mp.mpf) -> mp.mpf:
    # Csorgo and Faraway (1996), eq. 1.8, like xsf: 0 and 1 outside of the support
    # (1/(12 n), n/3), and clipped to [0, 1]
    lo = 1 / (12 * n)
    if x <= lo:
        return mp.mpf(0)
    if x >= n / 3:
        return mp.mpf(1)
    with wdps(10):
        y = r_cdf_cvm_inf(x) * (1 + lo) + _cvm_psi1_mod(x) / n
        return min(max(y, mp.mpf(0)), mp.mpf(1))


def _smirnov_terms(n: int, x: mp.mpf, js: range) -> Iterator[mp.mpf]:
    """The terms binom(n, j) (x + j/n)^(j - 1) (1 - x - j/n)^(n - j) of the Birnbaum-Tingey sum,
    for consecutive indices j in js."""
    choose = math.comb(n, js.start)
    for j in js:
        yield (
            mp.mpf(choose)
            * (x + mp.mpf(j) / n) ** (j - 1)
            * (mp.mpf(n - j) / n - x) ** (n - j)
        )
        choose = choose * (n - j) // (j + 1)


def _smirnov_jmax(n: int, x: mp.mpf | Fraction) -> int:
    """floor(n (1 - x)), exactly, also for an x with more digits than an f64."""
    return math.floor(n * (1 - _exact(x)))


def _smirnov(n: SupportsInt, x: mp.mpf) -> mp.mpf:
    """P(D_n^+ >= x), with the exact Birnbaum-Tingey sum (all its terms are positive)."""
    n = int(n)
    return x * mp.fsum(_smirnov_terms(n, x, range(_smirnov_jmax(n, x) + 1)))


def _smirnovc(n: SupportsInt, x: mp.mpf) -> mp.mpf:
    """1 - smirnov(n, x). Where that cancels, use the rest of the sum, since the full sum over
    j = 0, ..., n is 1 (Abel's identity); its terms alternate, but there are only about nx."""
    c = 1 - _smirnov(n, x)
    if c > 1e-3:
        return c
    n = int(n)
    with wdps(40):
        return x * mp.fsum(_smirnov_terms(n, x, range(_smirnov_jmax(n, x) + 1, n + 1)))


# Up to this n, the references are the Birnbaum-Tingey sum, which costs O(n) per call, like the
# exact sums of xsf.
SMIRNOV_MAX_COMPUTE_N: Final = 10**6


def _smirnov_upper(n: int, x: mp.mpf) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
    """(smirnov, smirnovc, smirnovp) from the rest of the Birnbaum-Tingey sum (see `_smirnovc`),
    x sum_{j < nx} (-1)^j binom(n, j) (x - j/n)^j (1 + x - j/n)^(n - j - 1) = 1 - smirnov, and
    its derivative term by term. Its terms reach about 2^(1.8 nx) relative to the sum."""
    with flint.ctx.workprec(2 * math.ceil(n * x) + 128):
        xa = flint.arb(float(x))
        s, ds, choose = flint.arb(0), flint.arb(0), flint.arb(1)
        for j in range(math.ceil(n * _exact(x))):
            a = xa - flint.arb(j) / n
            t = (-1) ** j * choose * a**j * (1 + a) ** (n - j - 1)
            s += t
            ds += t * (j / a + (n - j - 1) / (1 + a))
            choose *= flint.arb(n - j) / (j + 1)
        cdf, dcdf = xa * s, s + xa * ds
        if n * _exact(x) == 1:
            # the mean of the one-sided derivatives at the kink, like smirnovp
            dcdf -= flint.arb(1) / 2
        ys = 1 - cdf, cdf, -dcdf
        if min(y.rel_accuracy_bits() for y in ys) < 60:
            raise ArithmeticError("insufficient precision in the upper smirnov sum")
        return mp.mpf(ys[0]), mp.mpf(ys[1]), mp.mpf(ys[2])


def r_smirnov(n: mp.mpf, x: mp.mpf) -> mp.mpf:
    if n > SMIRNOV_MAX_COMPUTE_N:
        return _smirnov_upper(int(n), x)[0]
    with wdps(20):
        return _smirnov(n, x)


def r_smirnovc(n: mp.mpf, x: mp.mpf) -> mp.mpf:
    if n > SMIRNOV_MAX_COMPUTE_N:
        return _smirnov_upper(int(n), x)[1]
    with wdps(20):
        return _smirnovc(n, x)


def r_smirnovp(n: SupportsInt, x: mp.mpf) -> mp.mpf:
    # the derivative of the sum of smirnov, term by term, with a = x + j/n and b = 1 - a; the
    # term j = 0 is (1 - x)^n
    n = int(n)
    if n > SMIRNOV_MAX_COMPUTE_N:
        return _smirnov_upper(n, x)[2]
    with wdps(20):
        d = -n * (1 - x) ** (n - 1)
        for j in range(1, _smirnov_jmax(n, x) + 1):
            a, b = x + mp.mpf(j) / n, mp.mpf(n - j) / n - x
            t = a ** (j - 1) * b ** (n - j) + x * (j - 1) * a ** (j - 2) * b ** (n - j)
            d += mp.binomial(n, j) * (t - x * (n - j) * a ** (j - 1) * b ** (n - j - 1))
        return d


def r_smirnovi(n: mp.mpf, q: mp.mpf) -> mp.mpf:
    return _invert_unit(
        lambda x, _: _smirnov(n, x), q, 0.5 / require_mpf(mp.sqrt(n)), True
    )


def r_smirnovci(n: mp.mpf, p: mp.mpf) -> mp.mpf:
    return _invert_unit(lambda x, _: _smirnovc(n, x), p, 0.5 / require_mpf(mp.sqrt(n)))


def _arb_int(x: flint.arb) -> int:
    """The only integer in the ball `x`."""
    n = x.unique_fmpz()
    assert n is not None
    return int(n)


def _arb_kolmogn(n: flint.arb, x: flint.arb, sf: bool = False) -> flint.arb:
    """Durbin's exact matrix CDF, or twice the one-sided SF for x >= 1/2."""
    size = _arb_int(n)
    t = n * x
    if t <= 0.5:
        return flint.arb(int(sf))
    if x >= 1:
        return flint.arb(int(not sf))
    if x >= 0.5:
        last = _arb_int((n - t).floor())
        upper = 2 * (
            (1 - x) ** size
            + x
            * sum(
                math.comb(size, j)
                * ((t + j) / n) ** (j - 1)
                * ((n - t - j) / n) ** (size - j)
                for j in range(1, last + 1)
            )
        )
        return upper if sf else 1 - upper

    k = _arb_int(t.ceil())
    h, m = k - t, 2 * k - 1
    inv_fac = [flint.arb(1)]
    for i in range(1, m + 1):
        inv_fac.append(inv_fac[-1] / i)
    edge = [(1 - h**i) * inv_fac[i] for i in range(1, m + 1)]
    edge[-1] = (1 - 2 * h**m + max(2 * h - 1, 0) ** m) * inv_fac[m]
    matrix = flint.arb_mat(
        [
            [edge[i], *(inv_fac[i + 1 - j] if j <= i + 1 else 0 for j in range(1, m))]
            for i in range(m - 1)
        ]
        + [edge[::-1]]
    )
    cdf = (matrix**size)[k - 1, k - 1] * (n.fac() / n**size)
    return 1 - cdf if sf else cdf


def _kolmogorov(x: mp.mpf, deriv: bool = False) -> tuple[mp.mpf, mp.mpf]:
    """P(K >= x) = 2 sum_k>=1 (-1)^(k-1) exp(-2 k^2 x^2), or, for x < 1, its complement
    sqrt(2 pi) / x sum_k>=1 exp(-(2k - 1)^2 pi^2 / (8 x^2)); returns (sf, cdf), or their
    derivatives."""
    if x >= 1:
        s = mp.nsum(
            lambda k: require_mpf((-1) ** (k - 1)) * mp.exp(-2 * k * k * x * x),
            [1, mp.inf],
        )
        if deriv:
            s = mp.nsum(
                lambda k: (
                    require_mpf((-1) ** k) * 4 * k * k * x * mp.exp(-2 * k * k * x * x)
                ),
                [1, mp.inf],
            )
        return 2 * s, 1 - 2 * s if not deriv else -2 * s
    c = require_mpf(mp.sqrt(2 * mp.pi))

    def a(k: mp.mpf) -> mp.mpf:
        return (2 * k - 1) ** 2 * mp.pi**2 / 8

    s = c / x * mp.nsum(lambda k: mp.exp(-a(k) / x**2), [1, mp.inf])
    if deriv:
        s = (
            mp.nsum(
                lambda k: mp.exp(-a(k) / x**2) * (2 * a(k) / x**4 - 1 / x**2),
                [1, mp.inf],
            )
            * c
        )
    return (1 - s, s) if not deriv else (-s, s)


def r_kolmogorov(x: mp.mpf) -> mp.mpf:
    with wdps(20):
        return _kolmogorov(x)[0]


def r_kolmogc(x: mp.mpf) -> mp.mpf:
    with wdps(20):
        return _kolmogorov(x)[1]


def r_kolmogp(x: mp.mpf) -> mp.mpf:
    with wdps(20):
        return _kolmogorov(x, True)[0]


def r_kolmogi(q: mp.mpf) -> mp.mpf:
    return _invert_pos(lambda x: _kolmogorov(x)[0], q, 1, decreasing=True)


def r_kolmogci(p: mp.mpf) -> mp.mpf:
    return _invert_pos(lambda x: _kolmogorov(x)[1], p, 1)


def _wright_series(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> tuple[mp.mpf, mp.mpf]:
    """sum_k x^k / (k! Gamma(a k + b)) for a > 0, and the sum of the magnitudes of its terms;
    once a k + b > 0, the terms peak and then decrease in magnitude."""
    s, size, t, k, peaked, last = mp.mpf(0), mp.mpf(0), mp.mpf(1), 0, False, mp.mpf(0)
    while True:
        term = t * mp.rgamma(a * k + b)
        s += term
        size += abs(term)
        if a * k + b > 0:
            if k > 0 and abs(term) <= last:
                peaked = True
            if peaked and abs(term) <= mp.eps * abs(s):
                return s, size
            last = abs(term)
        k += 1
        t *= x / k


def _wright_bessel(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    """Phi(a, b; x) for a >= 0: exp(x) / Gamma(b) for a = 0 or x = 0, else the power series, with
    the digits that cancellation loses added."""
    if a == 0 or x == 0:
        return mp.exp(x) * mp.rgamma(b)
    extra = 0
    while True:
        with wdps(extra):
            s, size = _wright_series(a, b, x)
        if size <= 10**extra * abs(s):
            return s
        extra = (
            int(require_mpf(mp.log10(size / abs(s)))) + 1 if s else extra + mp.mp.dps
        )


def r_wright_bessel(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(10):
        return _wright_bessel(a, b, x)


def r_log_wright_bessel(a: mp.mpf, b: mp.mpf, x: mp.mpf) -> mp.mpf:
    with wdps(10):
        return require_mpf(mp.log(_wright_bessel(a, b, x)))


def r_wrightomega(x: mp.mpf) -> mp.mpf:
    # the solution w of w + log(w) = x, by Newton's method
    with wdps(10):
        w = x - require_mpf(mp.log(x)) if x > 1 else mp.exp(x)
        for _ in range(1000):
            dw = (w + require_mpf(mp.log(w)) - x) / (1 + 1 / w)
            w -= dw
            if abs(dw) <= mp.eps * abs(w):
                break
        return w


def _c(f: Callable[[mp.mpc], mp.mpc]) -> Callable[[mp.mpf, mp.mpf], mp.mpc]:
    """A reference for f(z), with z = re + i im."""

    def ref(re: mp.mpf, im: mp.mpf) -> mp.mpc:
        with wdps(xd(re, im)):
            return f(mp.mpc(re, im))

    ref.__name__ = f"c_{f.__name__}"
    return ref


c_riemann_zeta: Final = _c(mp.zeta)


def c_zeta(re: mp.mpf, im: mp.mpf, q: mp.mpf) -> Value:
    if im != 0 and q != 1:
        return _acb(lambda z, a: z.zeta(a), mp.mpc(re, im), q)
    return c_riemann_zeta(re, im) if q == 1 else r_hurwitz_zeta(re, q)


def c_wofz(z: mp.mpc) -> mp.mpc:
    return mp.exp(-z * z) * mp.erfc(-1j * z)


def c_lambertw(z: mp.mpc) -> mp.mpc:
    return mp.lambertw(z)


def c_hyp1f1(a: mp.mpf, b: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    with wdps(20):
        return mp.hyp1f1(a, b, mp.mpc(re, im), maxterms=10**6)


def _arb_whittaker_m[BallT: (flint.arb, flint.acb)](
    k: BallT, m: BallT, z: BallT
) -> BallT:
    return (-z / 2).exp() * z ** (m + 0.5) * z.hypgeom_1f1(m + 0.5 - k, 2 * m + 1)


def c_whittaker_m(kappa: mp.mpf, mu: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _acb(_arb_whittaker_m, kappa, mu, mp.mpc(re, im))


def _arb_whittaker_w[BallT: (flint.arb, flint.acb)](
    k: BallT, m: BallT, z: BallT
) -> BallT:
    return (-z / 2).exp() * z ** (m + 0.5) * z.hypgeom_u(m + 0.5 - k, 2 * m + 1)


def c_whittaker_w(kappa: mp.mpf, mu: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _acb(_arb_whittaker_w, kappa, mu, mp.mpc(re, im))


def c_hypu(a: mp.mpf, b: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    return _acb(lambda z, a, b: z.hypgeom_u(a, b), mp.mpc(re, im), a, b)


def c_hyp2f1(a: mp.mpf, b: mp.mpf, c: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    if (
        HYP2F1_CUT_RE.lo <= re <= HYP2F1_CUT_RE.hi
        and 0 < abs(im) <= HYP2F1_CUT_IM.hi
        and not _has_nonpos_int(a, b)
    ):
        value = _acb(flint.acb.hypgeom_2f1, mp.mpc(re, im), a, b, c)
        if not mp.isfinite(value):
            raise NoConvergence
        return value
    with wdps(20):
        return mp.hyp2f1(a, b, c, mp.mpc(re, im), maxterms=10**6)


def c_wrightomega(re: mp.mpf, im: mp.mpf) -> mp.mpc:
    # the solution w of w + log(w) = z, by Newton's method from W_K(e^z), with the unwinding
    # number K = ceil((Im z - pi) / (2 pi)), or for large |z|, where e^z can overflow, from
    # z - log(z), or e^z itself if it is tiny
    #
    # it stops at the precision of the result, since the rounding of the residual can keep |dw|
    # above that of the 10 extra digits
    z = mp.mpc(re, im)
    tol = mp.mpf(mp.eps)  # mp.eps itself follows the working precision
    with wdps(10):
        if abs(z) < 1e3:
            w = mp.lambertw(mp.exp(z), int(mp.ceil((im - mp.pi) / (2 * mp.pi))))
        elif re < 0 and abs(im) < mp.pi:
            return mp.exp(z)  # w = e^(z - w), with |w| < 10^-434
        else:
            w = z - mp.log(z)
        for _ in range(100):
            dw = (w + mp.log(w) - z) / (1 + 1 / w)
            w -= dw
            if abs(dw) <= tol * abs(w):
                return w
        raise NoConvergence


def _cbessel(
    f: Callable[[mp.mpf, mp.mpc], mp.mpc],
    v: mp.mpf,
    re: mp.mpf,
    im: mp.mpf | int,
    osc: bool = False,
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    with wdps(xd(v, re, im)):
        z = mp.mpc(re, im)
        y = f(v, z)
        if osc:
            return y, require_mpf(
                mp.sqrt(abs(mp.besselj(v, z)) ** 2 + abs(mp.bessely(v, z)) ** 2)
            )
        return y


def c_besselj(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    return _cbessel(mp.besselj, v, re, im, True)


def c_bessely(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    return _cbessel(mp.bessely, v, re, im, True)


def c_besseli(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    return _cbessel(mp.besseli, v, re, im)


def c_besselk(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    return _cbessel(mp.besselk, v, re, im)


def c_hankel1(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    return _cbessel(mp.hankel1, v, re, im)


def c_hankel2(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    return _cbessel(mp.hankel2, v, re, im)


def c_hankel1e(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # H1_v(z) e^(-iz)
    return _cbessel(lambda v, z: mp.hankel1(v, z) * mp.exp(-1j * z), v, re, im)


def c_hankel2e(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # H2_v(z) e^(iz)
    return _cbessel(lambda v, z: mp.hankel2(v, z) * mp.exp(1j * z), v, re, im)


def _hankel_prime(
    f: Callable[[mp.mpf, mp.mpc], mp.mpc],
    v: mp.mpf,
    re: mp.mpf,
    im: mp.mpf | int,
    n: SupportsInt,
) -> mp.mpc:
    """The n-th derivative 2^-n sum_k (-1)^k binom(n, k) H_(v - n + 2k)(z), DLMF 10.6.7."""
    n = int(n)
    terms = [
        (-1) ** k * mp.binomial(n, k) * f(v - n + 2 * k, mp.mpc(re, im))
        for k in range(n + 1)
    ]
    return mp.fsum(terms) / 2**n


def c_hankel1p(v: mp.mpf, re: mp.mpf, im: mp.mpf | int, n: SupportsInt) -> mp.mpc:
    with wdps(xd(v, re, im) + 10):
        return _hankel_prime(mp.hankel1, v, re, im, n)


def c_hankel2p(v: mp.mpf, re: mp.mpf, im: mp.mpf | int, n: SupportsInt) -> mp.mpc:
    with wdps(xd(v, re, im) + 10):
        return _hankel_prime(mp.hankel2, v, re, im, n)


def c_modified_fresnel(x: mp.mpf) -> tuple[mp.mpc, mp.mpc, mp.mpc, mp.mpc]:
    """F+, K+, F-, K-, with F+(x) = int_x^inf exp(i t^2) dt
    = sqrt(pi/2) (1/2 - C(u) + i (1/2 - S(u))), u = x sqrt(2/pi), and F- its conjugate;
    K+(x) = exp(-i (x^2 + pi/4)) F+(x) / sqrt(pi), and K-(x) its conjugate."""
    with wdps(2 * xd(x)):
        u = require_mpf(x * mp.sqrt(2 / mp.pi))
        fp = mp.sqrt(mp.pi / 2) * mp.mpc(0.5 - mp.fresnelc(u), 0.5 - mp.fresnels(u))
        kp = mp.exp(-1j * (x * x + mp.pi / 4)) * fp / mp.sqrt(mp.pi)
        return fp, kp, mp.conj(fp), mp.conj(kp)


def c_spin_sph_harm_y(
    s: SupportsInt, n: SupportsInt, m: SupportsInt, theta: mp.mpf, phi: mp.mpf
) -> mp.mpc:
    s, n, m = int(s), int(n), int(m)
    a, b = abs(m + s), abs(m - s)
    h = n - max(abs(s), abs(m))

    def harmonic(t: flint.arb, p: flint.arb) -> flint.acb:
        u, v = (t / 2).sin_cos()
        norm = (2 * n + 1) / (4 * flint.arb.pi())
        norm *= math.comb(2 * n, h + a)
        norm /= math.comb(2 * n, h)
        d = (-1) ** (s + max(0, m + s)) * norm.sqrt() * u**a * v**b
        return d * t.cos().jacobi_p(h, a, b) * flint.acb(0, m * p).exp()

    return mp.mpc(_arb_ball(harmonic, (theta, phi), mp.mp.prec))


def c_sph_harm_y(n: mp.mpf, m: SupportsInt, theta: mp.mpf, phi: mp.mpf) -> Ref:
    with wdps(xd(n) + 20):
        y = mp.spherharm(int(n), int(m), theta, phi)
        order = mp.mpf(int(m))
        return _ferrers_p(y, n, order, mp.cos(theta), _normalization(n, order, True))


# Functions of arrays: the scalar arguments come first, followed by the elements of the array.


def _exact(x: mp.mpf | float | Fraction) -> Fraction:
    n, d = x.as_integer_ratio()
    return Fraction(int(n), int(d))


def r_logsumexp(*xs: mp.mpf) -> mp.mpf:
    """ln(sum e^x); near 0, ln(1 + (e^m - 1) + the sum of the other e^x) with m = max x, whose
    two terms are accurate, so that they cancel only once (unlike the e^x - 1 of all x)."""
    with wdps(20):
        s = mp.fsum(map(mp.exp, xs))
        if not 0.5 < s < 2:
            return require_mpf(mp.log(s))
        i = xs.index(max(xs))
        rest = mp.fsum(mp.exp(x) for k, x in enumerate(xs) if k != i)
        return require_mpf(mp.log1p(mp.expm1(xs[i]) + rest))


def _softmax_sum(j: SupportsInt, xs: tuple[mp.mpf, ...]) -> mp.mpf:
    """sum e^(x_k - x_j) over k != j, with the exact differences, and without the x_k = -inf."""
    j = int(j)
    return mp.fsum(
        mp.exp(mp.fsub(x, xs[j], exact=True))
        for k, x in enumerate(xs)
        if k != j and x != -mp.inf
    )


def r_softmax(j: mp.mpf, *xs: mp.mpf) -> mp.mpf:
    with wdps(20):
        return 1 / (1 + _softmax_sum(j, xs))


def r_log_softmax(j: mp.mpf, *xs: mp.mpf) -> mp.mpf:
    with wdps(20):
        return require_mpf(-mp.log1p(_softmax_sum(j, xs)))


def c_cevalpoly(re: mp.mpf, im: mp.mpf, *c: mp.mpf) -> mp.mpc:
    """The exact value, with Horner's rule in Gaussian rationals; `c` starts at the highest
    degree."""
    zr, zi = _exact(re), _exact(im)
    yr = yi = Fraction(0)
    for ck in map(_exact, c):
        yr, yi = yr * zr - yi * zi + ck, yr * zi + yi * zr
    return mp.mpc(
        mp.fdiv(yr.numerator, yr.denominator), mp.fdiv(yi.numerator, yi.denominator)
    )


def _poisson_binom(p: Iterable[mp.mpf]) -> tuple[list[int], int]:
    """The exact pmf of the number of successes as integers c_k / d: the coefficients of
    prod (1 - p_i + p_i x), with the p_i = a_i / 2^e on a common denominator 2^e."""
    ps = list(map(_exact, p))
    e = max(f.denominator for f in ps)
    c = [1]
    for f in ps:
        a = f.numerator * (e // f.denominator)
        c = [x * (e - a) + y * a for x, y in zip([*c, 0], [0, *c], strict=True)]
    return c, e ** len(ps)


def r_poisson_binom_pmf(k: SupportsInt, *p: mp.mpf) -> mp.mpf:
    c, d = _poisson_binom(p)
    return mp.fdiv(c[int(k)], d)


def r_poisson_binom_cdf(k: SupportsInt, *p: mp.mpf) -> mp.mpf:
    c, d = _poisson_binom(p)
    return mp.fdiv(sum(c[: int(k) + 1]), d)


# the numbers of subsets of {1, ..., n} by their sum, for n = 0, 1, ...
_WILCOXON_COUNTS = [[1]]


def _wilcoxon_counts(n: int) -> list[int]:
    """The number of subsets of {1, ..., n} with the sum k, for k = 0, ..., n (n + 1) / 2: the
    coefficients of prod (1 + x^j), so 2^n times the pmf of the signed-rank statistic."""
    while len(_WILCOXON_COUNTS) <= n:
        m = len(_WILCOXON_COUNTS)
        c = [*_WILCOXON_COUNTS[-1], *[0] * m]
        _WILCOXON_COUNTS.append(
            [x + (c[k - m] if k >= m else 0) for k, x in enumerate(c)]
        )
    return _WILCOXON_COUNTS[n]


def r_wilcoxon_pmf(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    return mp.ldexp(_wilcoxon_counts(int(n))[int(k)], -int(n))


def r_wilcoxon_cdf(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    return mp.ldexp(sum(_wilcoxon_counts(int(n))[: int(k) + 1]), -int(n))


def r_wilcoxon_sf(n: SupportsInt, k: SupportsInt) -> mp.mpf:
    """P(T >= k)."""
    return mp.ldexp(sum(_wilcoxon_counts(int(n))[int(k) :]), -int(n))


def _osc_cz[ValueT: Value](
    y: ValueT, v: mp.mpf, z: mp.mpc, s: mp.mpf | int = 1
) -> ValueT | tuple[ValueT, mp.mpf]:
    """`osc_cz`: y with the scale s sqrt(|J_v(z)|^2 + |Y_v(z)|^2) for |z| > |v|."""
    if abs(z) > abs(v):
        return y, s * require_mpf(
            mp.sqrt(abs(mp.besselj(v, z)) ** 2 + abs(mp.bessely(v, z)) ** 2)
        )
    return y


def c_besselje(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # J_v(z) e^-|Im z|
    with wdps(xd(v, re, im)):
        z, s = mp.mpc(re, im), mp.exp(-abs(im))
        return _osc_cz(mp.besselj(v, z) * s, v, z, s)


def c_besselye(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # Y_v(z) e^-|Im z|
    with wdps(xd(v, re, im)):
        z, s = mp.mpc(re, im), mp.exp(-abs(im))
        return _osc_cz(mp.bessely(v, z) * s, v, z, s)


def c_besselie(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # I_v(z) e^-|Re z|
    return _cbessel(lambda v, z: mp.besseli(v, z) * mp.exp(-abs(z.real)), v, re, im)


def c_besselke(
    v: mp.mpf, re: mp.mpf, im: mp.mpf | int
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # K_v(z) e^z
    return _cbessel(lambda v, z: mp.besselk(v, z) * mp.exp(z), v, re, im)


def c_bessel_seq(
    kind: str, scaled: bool, v: mp.mpf, re: mp.mpf, im: mp.mpf | int, i: mp.mpf
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    v, z = v + i, mp.mpc(re, im)
    arb_v, sign = flint.arb(v), flint.acb(0, 1 if kind == "h1" else -1)

    def scale(w: flint.acb) -> flint.acb:
        if not scaled:
            return flint.acb(1)
        match kind:
            case "j" | "y":
                return flint.acb((-abs(w.imag)).exp())
            case "i":
                return flint.acb((-abs(w.real)).exp())
            case "k":
                return w.exp()
            case _:
                return (-sign * w).exp()

    def ref(f: Callable[[flint.acb, flint.arb], flint.acb]) -> mp.mpc:
        # Scaled in Arb, so that `_acb` resolves the scaled value.
        return _acb(lambda w: f(w, arb_v) * scale(w), z)

    if kind in ("h1", "h2"):
        return ref(lambda w, v: w.bessel_j(v) + sign * w.bessel_y(v))
    f = {
        "j": flint.acb.bessel_j,
        "y": flint.acb.bessel_y,
        "i": flint.acb.bessel_i,
        "k": flint.acb.bessel_k,
    }[kind]
    y = ref(f)
    if kind in ("j", "y") and abs(z) > v:
        other = flint.acb.bessel_y if kind == "j" else flint.acb.bessel_j
        return y, require_mpf(mp.sqrt(abs(y) ** 2 + abs(ref(other)) ** 2))
    return y


def c_jvp(
    v: mp.mpf, re: mp.mpf, im: mp.mpf, n: SupportsInt
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    with wdps(xd(v, re, im)):
        z = mp.mpc(re, im)
        return _osc_cz(_bessel_diff(mp.besselj, v, z, n, -1), v, z)


def c_yvp(
    v: mp.mpf, re: mp.mpf, im: mp.mpf, n: SupportsInt
) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    with wdps(xd(v, re, im)):
        z = mp.mpc(re, im)
        return _osc_cz(_bessel_diff(mp.bessely, v, z, n, -1), v, z)


def c_ivp(v: mp.mpf, re: mp.mpf, im: mp.mpf, n: SupportsInt) -> mp.mpc:
    with wdps(xd(v, re, im)):
        return _bessel_diff(mp.besseli, v, mp.mpc(re, im), n, 1)


def c_kvp(v: mp.mpf, re: mp.mpf, im: mp.mpf, n: SupportsInt) -> mp.mpc:
    with wdps(xd(v, re, im)):
        return _bessel_diff(mp.besselk, v, mp.mpc(re, im), n, 1)


def c_airy(re: mp.mpf, im: mp.mpf, scaled: bool = False) -> list[mp.mpc]:
    """Ai, Ai', Bi, Bi'; scaled like `airy_scaled`, i.e. Ai and Ai' by e^zeta, and Bi and Bi' by
    e^-|Re zeta|, with zeta = 2/3 z^(3/2)."""
    with wdps(xd(re, im) + 10):
        z = mp.mpc(re, im)
        ai, aip = mp.airyai(z), mp.airyai(z, derivative=1)
        bi, bip = mp.airybi(z), mp.airybi(z, derivative=1)
        if not scaled:
            return [ai, aip, bi, bip]
        zeta = 2 * z * mp.sqrt(z) / 3
        ea, eb = mp.exp(zeta), mp.exp(-abs(zeta.real))
        return [ai * ea, aip * ea, bi * eb, bip * eb]


def c_erfcx(z: mp.mpc) -> mp.mpc:
    return mp.exp(z * z) * mp.erfc(z)


def c_dawsn(z: mp.mpc) -> mp.mpc:
    return mp.sqrt(mp.pi) / 2 * mp.exp(-z * z) * mp.erfi(z)


def c_ndtr(z: mp.mpc) -> mp.mpc:
    return mp.erfc(-z / mp.sqrt(2)) / 2


def c_log_ndtr(z: mp.mpc) -> mp.mpc:
    # the principal branch; log1p for Re z > 0, where ndtr(z) can be close to 1
    if z.real > 0:
        return mp.log1p(-mp.erfc(z / mp.sqrt(2)) / 2)
    return mp.log(c_ndtr(z))


def c_fresnel(re: mp.mpf, im: mp.mpf) -> tuple[mp.mpc, mp.mpc]:
    with wdps(2 * xd(re, im)):
        z = mp.mpc(re, im)
        return mp.fresnels(z), mp.fresnelc(z)


def c_hyp1f0(a: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc:
    with wdps(10):
        return (1 - mp.mpc(re, im)) ** -a


def _acb(f: _AcbFn, *z: mp.mpf | mp.mpc) -> mp.mpc:
    """Arb's `f` of `acb` balls at the complex `z`, with increasing precision until each part is
    accurate to the working precision (a tiny part can be unresolved when the value is accurate),
    or is certainly below a quarter of the smallest subnormal, so that it may be exactly 0."""
    prec = mp.mp.prec
    while True:
        with flint.ctx.workprec(prec):
            y = f(
                *(
                    flint.acb(flint.arb(w.real), flint.arb(w.imag))
                    for w in map(mp.mpc, z)
                )
            )
        if all(
            p.rel_accuracy_bits() >= mp.mp.prec or abs(p) < flint.arb(math.ulp(0.0)) / 4
            for p in (y.real, y.imag)
        ):
            return mp.mpc(y)
        if prec > 2**14:
            raise NoConvergence
        prec *= 2


def c_hyp0f1(b: mp.mpf, re: mp.mpf, im: mp.mpf) -> mp.mpc | tuple[mp.mpc, mp.mpf]:
    # Arb, since mpmath's hyp0f1 can be far off for b < 0 (mpmath/mpmath#1216). For
    # 4|z| > (b - 1)^2, the scale of 0F1(; b; z) = Gamma(b) (-z)^(-v/2) J_v(x), with v = b - 1 and
    # x = 2 sqrt(-z).
    z = mp.mpc(re, im)
    y = _acb(lambda w: w.hypgeom_0f1(flint.arb(b)), z)
    if 4 * abs(z) <= (b - 1) ** 2:
        return y
    with wdps(xd(b, re, im)):
        v, x = b - 1, 2 * mp.sqrt(-z)
        env = require_mpf(
            mp.sqrt(abs(mp.besselj(v, x)) ** 2 + abs(mp.bessely(v, x)) ** 2)
        )
        return y, abs(mp.gamma(b)) * require_mpf(abs(z) ** (-v / 2)) * env


def _airy_zeros(i: int, k: SupportsInt, bi: bool = False) -> mp.mpf:
    """Output i of `airy_ai_zeros` (or `airy_bi_zeros`) for zero k: the zeros of Ai and Ai', the
    value of Ai at the zero of Ai', and the value of Ai' at the zero of Ai."""
    zero, f = (mp.airybizero, mp.airybi) if bi else (mp.airyaizero, mp.airyai)
    k = int(k)
    if i < 2:
        return zero(k, i)
    return f(zero(k, 1)) if i == 2 else f(zero(k), derivative=1)


def _bessel_zero(i: int, v: mp.mpf, k: SupportsInt) -> mp.mpf:
    """Output i of `bessel_zeros`: zero k of J_v, J_v', Y_v, or Y_v'. Unlike `bessel_zeros`,
    mpmath counts x = 0 as the first zero of J_0'."""
    k = int(k)
    if i < 2:
        return mp.besseljzero(v, k + (i == 1 and v == 0), i)
    return mp.besselyzero(v, k, i - 2)


def _bessel_zero_real(i: int, v: mp.mpf, k: SupportsInt) -> mp.mpf:
    """Refine the indexed mpmath seed with Arb Newton."""
    seed = _bessel_zero(i, v, k)
    with flint.ctx.workprec(max(512, 2 * mp.mp.prec)):
        order, x = flint.arb(v), flint.arb(float(seed))
        for _ in range(5):
            f = x.bessel_j if i < 2 else x.bessel_y
            z = f(order)
            r = order / x
            dz = r * z - f(order + 1)
            if i % 2:
                z, dz = dz, (r * r - 1) * z - dz / x
            step = z / dz
            if abs(step) < abs(x) * flint.arb(2) ** -mp.mp.prec:
                return mp.mpf(x - step)
            x = (x - step).mid()
    raise NoConvergence


def _y_zero(i: int, kind: int, c: mp.mpf, k: SupportsInt) -> Value:
    """Output i of `bessel_y0_zeros`, `bessel_y1_zeros`, or `bessel_y1_prime_zeros` (kind 0 to
    2): zero k of Y_0, Y_1, or Y_1', or the value there of Y_1, Y_0, or Y_1.

    The complex zeros (c = 1) are zeros of Y_n(-z) = (-1)^n (Y_n(z) + 2i J_n(z)) (DLMF 10.11.6),
    so by the leading terms of DLMF 10.17.3 and 10.17.4, they are near
    -(k - (2 kind + 1) / 4) pi + i ln(3) / 2, except for the first ones of Y_1 and Y_1'. They are
    found by Newton's method from there, and must not move by more than 1 (the spacing is pi)."""
    n, d, k = int(kind == 1), int(kind == 2), int(k)
    if not c:
        z = mp.besselyzero(n + d, k, d)
    else:
        if kind and k == 1:
            z0 = mp.mpc(-0.5, 0.8) if kind == 1 else mp.mpc(0.6, 0.9)
        else:
            z0 = mp.mpc(
                -(k - mp.mpf(2 * kind + 1) / 4) * mp.pi, require_mpf(mp.log(3)) / 2
            )
        z = mp.findroot(lambda z: mp.bessely(n + d, z, d), z0)
        if abs(z - z0) > 1:
            raise ArithmeticError(f"zero {z} is not near {z0}")
    return z if i == 0 else mp.bessely(1 - n, z)


# the zeros of `_jnjnp_zeros`, computed once per process
_JNJNP: list[tuple[mp.mpf, int, int, int]] = []


def _jnjnp_zeros() -> list[tuple[mp.mpf, int, int, int]]:
    """(x, n, m, p) of the zeros x of all J_n (p = 0) and J_n' (p = 1) below 72, in ascending
    order, where x is zero m of J_n or J_n', counting x = 0 as zero 0 of J_0'.

    The zeros are the sign changes on a grid with step 1/4, which is less than their spacing
    (> 2), polished with `_solve` at 30 digits. The orders n < 72 have all of them, since the
    zeros of J_n and J_n' are greater than n (DLMF 10.21.3). J_0' = -J_1 (DLMF 10.6.3), so they
    share their zeros, which are listed as those of J_1 first."""
    if not _JNJNP:
        big_x = 72
        with mp.workdps(30):
            zeros = [(mp.mpf(0), 0, 0, 1)]
            for n in range(big_x):
                for p in range(int(n > 0) + 1):
                    m = 0

                    def f(x: mp.mpf, n: int = n, p: int = p) -> mp.mpf:
                        return mp.besselj(n, x, p)

                    a, fa = mp.mpf(1) / 4, f(mp.mpf(1) / 4)
                    while a < big_x:
                        b = a + mp.mpf(1) / 4
                        fb = f(b)
                        if (fa < 0) != (fb < 0):
                            m += 1
                            zeros.append((_solve(f, a, b, fa, fb), n, m, p))
                        a, fa = b, fb
            zeros += [(x, 0, m, 1) for x, n, m, p in zeros if (n, p) == (1, 0)]
            _JNJNP.extend(sorted(zeros, key=lambda z: (z[0], z[3])))
    return _JNJNP


def r_jnjnp(i: int, nt: mp.mpf, k: SupportsInt) -> mp.mpf:
    """Output i of `bessel_j_jprime_zeros`, for zero k; the count `nt` doesn't change them."""
    zeros = _jnjnp_zeros()
    if len(zeros) < 1200:
        raise ArithmeticError("too few zeros")
    return mp.mpf(zeros[int(k) - 1][i])


def _kelvin_zero(kind: int, k: mp.mpf) -> mp.mpf:
    """Zero k of ber, bei, ker, kei, ber', bei', ker', or kei' (`_kelvin` kind 0 to 7), from the
    sign change within 1 of sqrt(2) pi (k + c / 8), by the leading terms of the expansions of
    DLMF 10.67 (the spacing is sqrt(2) pi)."""
    c = [-3, 1, -5, -1, 3, -1, -3, 1][kind]
    x0 = require_mpf(mp.sqrt(2) * mp.pi * (k + mp.mpf(c) / 8))

    def f(x: mp.mpf) -> mp.mpf:
        return _kelvin(kind, x)[0]

    a, b = x0 - 1, x0 + 1
    fa, fb = f(a), f(b)
    if (fa < 0) == (fb < 0):
        raise ArithmeticError(f"no zero near {x0}")
    return _solve(f, a, b, fa, fb)


def _erf_zero(k: mp.mpf) -> mp.mpc:
    """Zero k of erf in the first quadrant, by Newton's method from DLMF 7.13.1 and 7.13.2; it
    must not move by more than a quarter of the spacing, about pi / (sqrt(2) lambda)."""
    lam = require_mpf(mp.sqrt((k - mp.mpf(1) / 8) * mp.pi))
    mu = require_mpf(mp.log(lam * mp.sqrt(2 * mp.pi)))
    t = (1 - mu + mu**2 / 2) / (16 * lam**3)
    z0 = mp.mpc(lam - mu / (4 * lam) + t, lam + mu / (4 * lam) + t)
    z = mp.findroot(
        mp.erf, z0, solver="newton", df=lambda z: 2 / mp.sqrt(mp.pi) * mp.exp(-(z**2))
    )
    if abs(z - z0) > mp.pi / (4 * require_mpf(mp.sqrt(2)) * lam):
        raise ArithmeticError(f"zero {z} is not near {z0}")
    return z


def _fresnel_zero(i: int, k: mp.mpf) -> mp.mpc:
    """Zero k of S (i = 0) or C (i = 1) in the first quadrant, by Newton's method from
    DLMF 7.13.5 to 7.13.7; it must not move by more than a quarter of the spacing, about
    2 / lambda."""
    lam = require_mpf(2 * mp.sqrt(k) if i == 0 else mp.sqrt(4 * k - 1))
    alpha = require_mpf(2 / mp.pi * mp.log(mp.pi * lam))
    z0 = mp.mpc(
        lam + alpha * (alpha * mp.pi - 4) / (8 * mp.pi * lam**3), alpha / (2 * lam)
    )
    f, df = (mp.fresnels, mp.sin) if i == 0 else (mp.fresnelc, mp.cos)
    z = mp.findroot(f, z0, solver="newton", df=lambda z: df(mp.pi * z**2 / 2))
    if abs(z - z0) > 1 / (2 * lam):
        raise ArithmeticError(f"zero {z} is not near {z0}")
    return z


def _gauss_rule(
    base: str, n: int, k: int, a: mp.mpf | float, b: mp.mpf | float
) -> tuple[mp.mpf, mp.mpf]:
    """Node and weight k (from 1, ascending) of the n-point Gauss rule of the Jacobi (base "j",
    with alpha = a and beta = b), generalized Laguerre ("l", with alpha = a), or Hermite ("h")
    polynomials.

    The node is found by bisection to 30 digits with Sturm sequences: the number of zeros of p_n
    above x is the number of sign changes of p_0(x), ..., p_n(x), with the recurrences of
    DLMF 18.9.2 and Table 18.9.1 (normalized to positive leading coefficients). The weights are
    c / ((1 - x^2) p_n'(x)^2) (Jacobi, with p_n' from DLMF 18.9.15),
    Gamma(n + a + 1) / (n! x p_n'(x)^2) (Laguerre, with 18.9.23), and
    2^(n-1) n! sqrt(pi) / (n p_(n-1)(x))^2 (Hermite)."""
    one, a, b = mp.mpf(1), mp.mpf(a), mp.mpf(b)
    if base == "j":
        lo, hi = -one, one

        def p1(x: mp.mpf) -> mp.mpf:
            return a + 1 + (a + b + 2) * (x - 1) / 2

        s, t = a + b, a * a - b * b

        def rec(j: int) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
            u = 2 * (j + 1) * (j + s + 1) * (2 * j + s)
            return (
                (2 * j + s) * (2 * j + s + 1) * (2 * j + s + 2) / u,
                t * (2 * j + s + 1) / u,
                2 * (j + a) * (j + b) * (2 * j + s + 2) / u,
            )

    elif base == "l":
        lo, hi = mp.mpf(0), 4 * n + 2 * a + 10

        def p1(x: mp.mpf) -> mp.mpf:
            return x - a - 1

        def rec(j: int) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
            return (one, -(2 * j + a + 1), j * (j + a))

    else:
        hi = require_mpf(mp.sqrt(2 * n + 2))
        lo = -hi

        def p1(x: mp.mpf) -> mp.mpf:
            return 2 * x

        def rec(j: int) -> tuple[mp.mpf, mp.mpf, mp.mpf]:
            return (2 * one, mp.mpf(0), 2 * one * j)

    coef = [rec(j) for j in range(1, n)]

    def above(x: mp.mpf) -> int:
        """The number of zeros of p_n above x."""
        p, q, count = p1(x), one, 0
        if p < 0:
            count += 1
        for aj, bj, cj in coef:
            p, q = (aj * x + bj) * p - cj * q, p
            if (p < 0) != (q < 0):
                count += 1
        return count

    if (base == "h" or (base == "j" and a == b)) and 2 * k - 1 == n:
        x = mp.mpf(0)  # the middle node of a symmetric rule
    else:
        while hi - lo > mp.mpf(10) ** -30 * max(abs(lo), abs(hi)):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if above(mid) > n - k else (lo, mid)
        x = (lo + hi) / 2
    if base == "j":
        c = require_mpf(2 ** (a + b + 1) * mp.gamma(n + a + 1) * mp.gamma(n + b + 1))
        c /= mp.gamma(n + a + b + 1) * mp.factorial(n)
        dp = require_mpf((n + a + b + 1) / 2 * mp.jacobi(n - 1, a + 1, b + 1, x))
        w = c / ((1 - x) * (1 + x) * dp**2)
    elif base == "l":
        w = mp.gamma(n + a + 1) / (
            mp.factorial(n) * x * mp.laguerre(n - 1, a + 1, x) ** 2
        )
    else:
        w = (
            2 ** (n - 1)
            * mp.factorial(n)
            * mp.sqrt(mp.pi)
            / (n * mp.hermite(n - 1, x)) ** 2
        )
    return x, w


def _chebyshev_rule(base: str, n: int, k: int) -> tuple[mp.mpf, mp.mpf]:
    """Node and weight k (from 1, ascending) of the n-point Gauss rule of T_n (base "t") or U_n
    ("u"), in closed form: the zeros of DLMF 18.5.1 and 18.5.2, and the weights of DLMF 3.5.23
    for T_n, and pi / (n + 1) sin(k pi / (n + 1))^2 for U_n."""
    if base == "t":
        th = (2 * k - 1) * mp.pi / (2 * n)
        return -mp.cos(th) if 2 * k - 1 != n else mp.mpf(0), mp.pi / n
    th = k * mp.pi / (n + 1)
    return -mp.cos(th) if 2 * k != n + 1 else mp.mpf(0), mp.pi / (n + 1) * mp.sin(
        th
    ) ** 2


def _gauss(
    i: int,
    n: SupportsInt,
    k: SupportsInt,
    base: str,
    a: mp.mpf | float = 0,
    b: mp.mpf | float = 0,
    *,
    scale: mp.mpf | int = 1,
    shift: bool = False,
) -> mp.mpf:
    """Node (i = 0) or weight (i = 1) k of the n-point rule of `_gauss_rule` or `_chebyshev_rule`,
    for x = scale t, or for x = (1 + t) / 2 with shift, which multiply the weights by scale or by
    2^(-a - b - 1) (for the Jacobi weight function)."""
    n, k = int(n), int(k)
    with wdps(xd(n) + 10):
        if base in "tu":
            a = b = mp.mpf(-1 if base == "t" else 1) / 2
            t, w = _chebyshev_rule(base, n, k)
        else:
            t, w = _gauss_rule(base, n, k, a, b)
        if shift:
            return (1 + t) / 2 if i == 0 else require_mpf(w * 2 ** (-a - b - 1))
        return scale * (t if i == 0 else w)


def r_bernoulli(n: SupportsInt) -> mp.mpf:
    return mp.bernoulli(int(n))


def r_euler(n: SupportsInt) -> mp.mpf:
    return mp.eulernum(int(n))


def _legendre_endpoint_rule(
    i: int, n: SupportsInt, k: SupportsInt, lobatto: bool
) -> mp.mpf:
    """Use Jacobi Sturm counts for the interior nodes and Legendre values for the weights."""
    n, k = int(n), int(k)
    with wdps(xd(n) + 10):
        if k == 1 or (lobatto and k == n):
            if i == 0:
                return mp.mpf(-1 if k == 1 else 1)
            return mp.mpf(2) / (n * (n - int(lobatto)))
        x, _ = _gauss_rule("j", n - 1 - int(lobatto), k - 1, int(lobatto), 1)
        if i == 0:
            return x
        p = require_mpf(mp.legendre(n - 1, x))
        if lobatto:
            return 2 / (n * (n - 1) * p**2)
        return (1 - x) / (n * n * p**2)


def r_gauss(f: str, i: int, n: mp.mpf, k: mp.mpf, *p: mp.mpf) -> mp.mpf:
    """Node (i = 0) or weight (i = 1) k of the n-point rule of `roots_{f}`, with its parameters
    p, as a transformed Jacobi, Laguerre, or Hermite rule."""
    match f:
        case "jacobi" | "sh_jacobi":
            return _gauss(i, n, k, "j", *p, shift=f.startswith("sh_"))
        case "gengegenbauer":
            return _gauss(i, n, k, "j", p[0] - p[1], p[1] - 1, shift=True)
        case "legendre" | "sh_legendre":
            return _gauss(i, n, k, "j", shift=f.startswith("sh_"))
        case "legendre_lobatto" | "legendre_radau":
            return _legendre_endpoint_rule(i, n, k, f == "legendre_lobatto")
        case "gegenbauer":
            return _gauss(i, n, k, "j", p[0] - 0.5, p[0] - 0.5)
        case "genlaguerre" | "laguerre":
            return _gauss(i, n, k, "l", *p)
        case "hermite_h" | "hermite_he":
            return _gauss(
                i, n, k, "h", scale=1 if f == "hermite_h" else require_mpf(mp.sqrt(2))
            )
    # the Chebyshev rules: C and S are 2 T and U of x / 2
    base, scale = {"t": ("t", 1), "u": ("u", 1), "c": ("t", 2), "s": ("u", 2)}[f[-1]]
    return _gauss(i, n, k, base, scale=scale, shift=f.startswith("sh_"))


SPECS: list[Spec] = []
# section titles, in order, with their heading level: 2 for the groups of the crate docs
# (src/lib.rs), and 3 for their subgroups
SECTIONS: dict[str, int] = {}


def section(title: str, level: int = 2) -> None:
    SECTIONS[title] = level


def add(
    name: str,
    args: str,
    ref: RefFn,
    *domains: Domain,
    f32_edges: tuple[tuple[float, ...], ...] = (),
    **kw: Unpack[_SpecOptions],
) -> None:
    """Add a spec for the function `name` with the space-separated argument names `args` to the
    last section."""
    spec = Spec(name, tuple(args.split()), ref, list(domains), list(SECTIONS)[-1], **kw)
    SPECS.append(spec)
    if f32_edges:
        narrowed = [
            f32_domain(dom, f"{name}_f32", f32_edges if i == len(domains) - 1 else ())
            for i, dom in enumerate(domains)
        ]
        SPECS.append(replace(spec, name=f"{name}#f32", domains=narrowed))


def f32_domain(dom: Domain, call: str, edges: tuple[tuple[float, ...], ...]) -> Domain:
    """Round inputs to f32, clipping the log-uniform bounds to its finite range."""
    dists = [
        LU(max(d.lo, F32_TINY), min(d.hi, F32_MAX), d.sign) if isinstance(d, LU) else d
        for d in dom.dists
    ]
    return D(
        *dists,
        n=dom.n,
        call=call,
        sampler=lambda rng: tuple(as_f32(d.sample(rng)) for d in dists),
        edges=edges,
    )


def root_domain(
    fwd: str,
    F: _RealFn,
    args: str,
    dists: Mapping[str, Dist],
    where: (tuple[str, Callable[[float, float, float, float], bool]] | None) = None,
    n: int = 500,
    *,
    p_max: tuple[str, _RealFn] | None = None,
    unique: bool = False,
) -> Domain:
    """Domain of the inverse of `fwd` with respect to one of its arguments: the arguments of `fwd`
    are sampled from `dists` (in order, and if given, until `where` holds for them), and in
    `args`, p = F(...) at 20 digits, rounded to f64 (and resampled if 0 or 1), replaces the
    argument, so that the root is near its sample. If given, p_max supplies a label for
    the ceiling condition and a callable returning the ceiling, which p must be below. With
    `unique`, for an F that is monotone in the argument over the whole sampled box, the domain
    has `backward(args, root)`, |F(...) - p| in ulps of p with `root` in place of the argument."""
    names = list(dists)
    params = args.split()
    (root_name,) = set(names) - set(params)
    call = f"p = {fwd}({', '.join(names)})"
    cond = f"{where[0]}, " if where else ""
    pretty_cond = cond.replace(">=", "\u2265")
    pretty_call = f"p = {fwd}({', '.join(GREEK.get(a, a) for a in names)})"
    ceiling = f", {p_max[0]}" if p_max else ""

    def sampler(r: Random) -> list[float]:
        while True:
            v = {k: d.sample(r) for k, d in dists.items()}
            if where and not where[1](*v.values()):
                continue
            with mp.workdps(20):
                values = tuple(map(mp.mpf, v.values()))
                p = float(F(*values))
                if 0 < p < 1 and (p_max is None or p < p_max[1](*values)):
                    v["p"] = p
                    return [v[a] for a in params]

    def backward(inputs: tuple[float, ...], root: float) -> float:
        v = dict(zip(params, inputs, strict=True)) | {root_name: root}
        return float(abs(F(*(mp.mpf(v[a]) for a in names)) - v["p"]) / math.ulp(v["p"]))

    dom = D(*dists.values())
    return D(
        sampler=sampler,
        label=f"{dom.desc(names)}, {cond}{call}{ceiling}",
        pretty=f"{dom.pretty(names)}<br>{pretty_cond}{pretty_call}{ceiling.replace('<', '&lt;')}",
        n=n,
        backward=backward if unique else None,
    )


def above_neg_reciprocal(r: Random, dist: Dist, ulps: int) -> tuple[float, float]:
    lam = dist.sample(r)
    boundary = -1 / lam
    # The rounded reciprocal may already be strictly inside the domain.
    first = 0 if math.fma(lam, boundary, 1) > 0 else 1
    return math.nextafter(
        boundary, math.inf, steps=r.randint(first, first + ulps - 1)
    ), lam


INV_E: float = float(-1 / mp.e)  # the smallest f64 > -1/e
if INV_E < -1 / mp.e:
    INV_E = math.nextafter(INV_E, 0)


def a_pm_sqrt_a(r: Random) -> tuple[float, float]:
    """(a, x) with a in [10, 1e8] (log), and x in a +- 6 sqrt(a): the transition region."""
    a = 10 ** r.uniform(1, 8)
    return a, max(0.0, a + r.uniform(-6, 6) * a**0.5)


A_PM_SQRT_A = D(
    sampler=a_pm_sqrt_a,
    label="a in [10, 1e8] (log), x in a +- 6 sqrt(a)",
    pretty=f"{nobreak('a', IN, LU(10, 1e8).pretty())} (log), "
    + nobreak("x", IN, f"a {PM} 6{SQRT}a"),
)


def ab_mu_pm_sigma(max_log: int) -> Domain:
    """Shapes log-uniform from 100, with x within 6 sigma of the mean."""

    def sample(r: Random) -> tuple[float, float, float]:
        a, b = 10 ** r.uniform(2, max_log), 10 ** r.uniform(2, max_log)
        mu = a / (a + b)
        return a, b, mu + r.uniform(-6, 6) * (mu * (1 - mu) / (a + b + 1)) ** 0.5

    return D(
        sampler=sample,
        label=f"a, b in [100, 1e{max_log}] (log), x in mu +- 6 sigma",
        pretty=f"{nobreak('a, b', IN, LU(100, 10**max_log).pretty())} (log), "
        + nobreak("x", IN, f"{MU} {PM} 6{SIGMA}"),
    )


def v_near_half_int(r: Random) -> tuple[float, float]:
    """(v, x) with v in -k - 1/2 +- [1e-12, 1e-3] (log) for k in {0, ..., 20}, and x in [0, 100]."""
    t = 10 ** r.uniform(-12, -3)
    return -r.randint(0, 20) - 0.5 + r.choice((-1, 1)) * t, r.uniform(0, 100)


V_NEAR_HALF_INT = D(
    sampler=v_near_half_int,
    label="v in -k - 1/2 +- [1e-12, 1e-3] (log), k in {0, ..., 20}, x in [0, 100]",
    pretty=nobreak("v", IN, f"{MINUS}k {MINUS} {HALF} {PM} {LU(1e-12, 1e-3).pretty()}")
    + f" (log), {nobreak('k', IN, Int(0, 20).pretty())}, {nobreak('x', IN, U(0, 100).pretty())}",
)

CZ = D(U(-20, 20), U(-20, 20), n=5000)


def erf_diagonal(rng: Random) -> tuple[float, float]:
    radius = rng.uniform(20, 100)
    angle = math.pi / 4 + rng.uniform(-0.01, 0.01)
    return (
        rng.choice((-1, 1)) * radius * math.cos(angle),
        rng.choice((-1, 1)) * radius * math.sin(angle),
    )


erf_axis_distance = LU(1e-10, 0.1, 0)
ERF_STRIPS = (
    D(
        sampler=erf_diagonal,
        label="|z| in [20, 100], |arg(|Re z| + i |Im z|) - pi/4| <= 0.01",
        pretty=nobreak("|z|", IN, "[20, 100]")
        + f"<br>|arg(|Re z| + i |Im z|) {MINUS} {_u(math.pi)}/4| \u2264 0.01",
        n=2000,
    ),
    D(
        sampler=lambda r: (
            erf_axis_distance.sample(r),
            r.choice((-1, 1)) * r.uniform(1, 100),
        ),
        label="re in +-[1e-10, 0.1] (log), im in +-[1, 100]",
        pretty=nobreak("Re z", IN, erf_axis_distance.pretty())
        + f" (log)<br>{nobreak('Im z', IN, PM + '[1, 100]')}",
        n=2000,
    ),
    D(
        sampler=lambda r: (
            r.choice((-1, 1)) * r.uniform(1, 100),
            erf_axis_distance.sample(r),
        ),
        label="re in +-[1, 100], im in +-[1e-10, 0.1] (log)",
        pretty=nobreak("Re z", IN, PM + "[1, 100]")
        + f"<br>{nobreak('Im z', IN, erf_axis_distance.pretty())} (log)",
        n=2000,
    ),
)


def complex_parts(names: str, re: Dist, im: Dist, n: int = 5000) -> Domain:
    """The complex arguments `names` (e.g. "x y z"), as (real, imaginary) pairs, with the real
    parts from `re`, and the imaginary parts from `im`."""
    vs = names.split()

    def part(p: str, d: Dist) -> str:
        s = nobreak(", ".join(f"{p} {v}" for v in vs), IN, d.pretty())
        return s + (" (log)" if _is_log(d) else "")

    return D(
        *[d for _ in vs for d in (re, im)],
        n=n,
        pretty=f"{part('Re', re)}, {part('Im', im)}",
    )


# the number of zeros or numbers of the functions with a const `N`; must match src/main.rs and
# harness.cpp
ZEROS_N = 500


def each_k(hi: int = ZEROS_N, lo: int = 1) -> Domain:
    """Each k in {lo, ..., hi}, once."""
    return D(Each(lo, hi), n=hi - lo + 1)


def nk_domain(nd: Dist, params: Mapping[str, Dist], n: int = 1000) -> Domain:
    """n from `nd`, k in {1, ..., n}, and the `params`."""

    def sample(r: Random) -> tuple[float, ...]:
        m = int(nd.sample(r))
        return (m, r.randint(1, m), *(d.sample(r) for d in params.values()))

    log = " (log)" if _is_log(nd) else ""
    return D(
        sampler=sample,
        label=", ".join(
            [f"n in {nd.desc()}", "k in {1, ..., n}"]
            + [f"{a} in {d.desc()}" for a, d in params.items()]
        ),
        pretty=", ".join(
            [
                nobreak("n", IN, nd.pretty()) + log,
                nobreak("k", IN, f"{{1, {ELLIPSIS}, n}}"),
            ]
            + [nobreak(GREEK.get(a, a), IN, d.pretty()) for a, d in params.items()]
        ),
        n=n,
    )


section("Airy functions")
for i, f in enumerate(["Ai", "Ai'", "Bi", "Bi'"]):
    add(
        f"airy[{i}]",
        "x",
        lambda x, i=i: _airy(x)[i],
        D(U(-20, 20)),
        D(LU(1e-300, 1e6, 0)),
        D(U(103.9, 106), n=1000),
        note="airy",
    )
for i in range(4):
    dom = D(U(0, 20)) if i < 2 else D(U(-20, 20))
    dom2 = D(LU(1e-300, 1e6)) if i < 2 else D(LU(1e-300, 1e6, 0))
    add(
        f"airy_scaled[{i}]",
        "x",
        lambda x, i=i: _airy(x, True)[i],
        dom,
        dom2,
        note="airy",
    )
for f, scaled in [("airy", False), ("airy_scaled", True)]:
    for i in range(4):
        add(
            f"{f}[{i}]#c",
            "re im",
            lambda re, im, i=i, scaled=scaled: c_airy(re, im, scaled)[i],
            CZ,
            complex=True,
        )
for i in range(4):
    add(
        f"airy_integrals[{i}]",
        "x",
        lambda x, i=i: _osc_airy_int(x, i),
        D(U(0, 30)),
        D(LU(1e-300, 1e3)),
        D(U(-50, -0.1), n=2000, note="zeros_c" if i == 1 else ""),
        note="zeros_c" if i == 3 else "",
    )

for f in ["ai", "bi"]:
    for i in range(4):
        add(
            f"airy_{f}_zeros.{i}",
            "k",
            lambda k, i=i, bi=f == "bi": _airy_zeros(i, k, bi),
            each_k(),
            note="zeros_n",
        )

section("Elliptic functions and integrals")
for f, r in [("ellipk", r_ellipk), ("ellipe", r_ellipe)]:
    add(f, "m", r, D(U(0, 1)), D(Offset(1, LU(1e-16, 1), -1)), D(LU(1e-300, 1e300, -1)))
for f, r in [("ellipkinc", r_ellipkinc), ("ellipeinc", r_ellipeinc)]:
    add(
        f,
        "phi m",
        r,
        D(U(0, math.pi / 2), U(0, 1)),
        D(LU(1e-3, 1e3, 0), Offset(1, LU(1e-3, 1e5), -1)),
        D(LU(1e-3, 1e300, 0), Offset(1, LU(1e-3, 1e300), -1)),
    )
add("ellipkm1", "p", r_ellipkm1, D(U(0, 1)), D(LU(1e-300, 1)))


def ellippi_pv_domain(args: str, *dists: U) -> Domain:
    pretty = [nobreak("n", IN, "(1, 10]")]
    pretty.extend(
        nobreak(GREEK.get(arg, arg), IN, dist.pretty())
        for arg, dist in zip(args.split(), dists, strict=True)
    )
    return D(U(math.nextafter(1.0, math.inf), 10), *dists, pretty=", ".join(pretty))


add(
    "ellippi",
    "n m",
    r_ellippi,
    D(U(-10, 0.99), U(0, 0.99)),
    D(U(-10, 0.99), U(-10, 0)),
    ellippi_pv_domain("m", U(0, 0.99)),
    ellippi_pv_domain("m", U(-10, 0)),
    cpp=False,
    note="arb",
)
add(
    "ellippiinc",
    "n phi m",
    r_ellippiinc,
    D(U(-10, 0.99), U(0, math.pi / 2), U(0, 0.99)),
    D(U(-10, 0.99), U(-20, 20), U(-10, 0)),
    ellippi_pv_domain("phi m", U(0, math.pi / 2), U(0, 0.99)),
    ellippi_pv_domain("phi m", U(-20, 20), U(-10, 0)),
    cpp=False,
    note="arb",
)
add(
    "elliprc",
    "x y",
    r_elliprc,
    D(LU(1e-3, 1e3), LU(1e-3, 1e3)),
    D(LU(1e-300, 1e300), LU(1e-300, 1e300)),
)
for f, r in [("elliprd", r_elliprd), ("elliprf", r_elliprf), ("elliprg", r_elliprg)]:
    add(
        f,
        "x y z",
        r,
        D(U(0, 10), U(0, 10), U(0, 10)),
        D(LU(1e-300, 1e300), LU(1e-300, 1e300), LU(1e-300, 1e300)),
    )
add(
    "elliprj",
    "x y z p",
    r_elliprj,
    D(U(0, 10), U(0, 10), U(0, 10), U(0, 10)),
    D(LU(1e-300, 1e300), LU(1e-300, 1e300), LU(1e-300, 1e300), LU(1e-300, 1e300)),
)
add(
    "elliprj#pv",
    "x y z p",
    lambda x, y, z, p: mp.re(_acb(flint.acb.elliptic_rj, x, y, z, p)),
    D(U(0, 5), U(0.1, 5), U(0.1, 5), U(-5, -0.1), n=2000),
    note="arb",
)
# in the right half-plane, where Carlson's duplication algorithm converges to the integral; Arb,
# since mpmath's complex elliprj can be inaccurate
for f, r, names in [
    ("elliprc", flint.acb.elliptic_rc, "x y"),
    ("elliprd", flint.acb.elliptic_rd, "x y z"),
    ("elliprf", flint.acb.elliptic_rf, "x y z"),
    ("elliprg", flint.acb.elliptic_rg, "x y z"),
    ("elliprj", flint.acb.elliptic_rj, "x y z p"),
]:
    add(
        f"{f}#c",
        " ".join(f"{v}r {v}i" for v in names.split()),
        # pyrefly: ignore [bad-argument-type, implicit-any-lambda]  # pyrefly bug: keyword-only lambda defaults
        lambda *a, r=r: _acb(r, *(mp.mpc(*a[i : i + 2]) for i in range(0, len(a), 2))),
        complex_parts(names, U(0, 10), U(-10, 10)),
        complex_parts(names, LU(1e-300, 1e300), LU(1e-300, 1e300, 0)),
        complex=True,
    )
for i in range(4):
    add(
        f"ellipj.{i}",
        "u m",
        lambda u, m, i=i: _osc_ellipj(u, m, i),
        D(U(-10, 10), U(0, 1)),
        D(LU(1e-3, 1e3, 0), Offset(1, LU(1e-16, 1), -1)),
        D(U(-20, 20), LU(1e-6, 10, -1), n=2000),
        D(LU(1e-2, 1e8), LU(1e-14, 1e-9), n=2000),
        note="zeros_c" if i != 2 else "",
    )
    add(
        f"ellipj.{i}#c",
        "ur ui m",
        lambda re, im, m, i=i: c_ellipj(re, im, m, i),
        D(U(-1, 1), U(-1, 1), U(0.05, 0.95), n=1000),
        cpp=False,
        complex=True,
    )
add(
    "ellipcel",
    "kc p a b",
    r_ellipcel,
    D(LU(1e-16, 1), LU(1e-3, 100), U(-1, 1), U(-1, 1)),
    D(LU(1e-16, 1), LU(1e-3, 10, -1), U(-1, 1), U(-1, 1)),
    cpp=False,
    note="ellipcel",
)


def r_jacobi_theta(j: mp.mpf, z: mp.mpf | mp.mpc, q: mp.mpf | mp.mpc) -> int | mp.mpc:
    if not q:
        return int(j >= 3)
    return _acb(_arb_theta(j), z, q)


def _arb_theta(j: mp.mpf) -> Callable[[flint.acb, flint.acb], flint.acb]:
    def theta(z: flint.acb, q: flint.acb) -> flint.acb:
        pi = flint.arb.pi()
        return flint.acb.modular_theta(z / pi, q.log() / flint.acb(0, pi))[int(j) - 1]

    return theta


def r_jacobi_theta_ln(
    j: mp.mpf, z: mp.mpf | mp.mpc, q: mp.mpf | mp.mpc
) -> tuple[mp.mpf | mp.mpc, int]:
    if not q:
        return mp.log(int(j >= 3)), 1
    theta = _arb_theta(j)
    log_abs = not isinstance(z, mp.mpc)

    # The logarithm in Arb, so that `_acb` resolves it.
    def ln_theta(z: flint.acb, q: flint.acb) -> flint.acb:
        y = theta(z, q)
        if y.is_zero():  # exactly, where Arb's logarithm is NaN
            raise ZeroDivisionError
        return flint.acb(abs(y).log()) if log_abs else y.log()

    try:
        y = _acb(ln_theta, z, q)
    except ZeroDivisionError:
        y = mp.mpc("-inf")
    return (y.real if log_abs else y), 1


def sample_theta_peak(r: Random) -> tuple[int, float, float]:
    j = r.randint(1, 4)
    gap = LU(1e-12, 1e-4).sample(r)
    # Negative nomes exchange the theta_3 and theta_4 peaks.
    q = 1 - gap
    peak_index = j
    if j >= 3 and r.getrandbits(1):
        q, peak_index = -q, 7 - j
    shift = math.pi / 2 if peak_index in (1, 4) else 0
    return j, shift + r.uniform(-8, 8) * math.sqrt(gap), q


THETA_DOMAINS = (
    D(Int(1, 4), U(-10, 10), U(0, 1)),
    D(Int(3, 4), U(-10, 10), U(-1, 0)),
    D(Int(1, 4), U(-math.pi, math.pi), Offset(1, LU(1e-8, 0.1), -1)),
    D(Int(3, 4), U(-math.pi, math.pi), Offset(-1, LU(1e-8, 0.1))),
    D(
        sampler=sample_theta_peak,
        label="j in {1, ..., 4}, z within 8 sqrt(d) of a peak, "
        "d = 1-|q| in [1e-12, 1e-4] (log)",
        pretty="j ∈ {1, …, 4}, z within 8√δ of a peak, δ = 1 − |q| ∈ [10⁻¹², 10⁻⁴] (log)",
    ),
)
add("jacobi_theta", "j z q", r_jacobi_theta, *THETA_DOMAINS, cpp=False, note="arb")
add(
    "jacobi_theta_ln",
    "j z q",
    r_jacobi_theta_ln,
    *THETA_DOMAINS,
    D(Int(1, 4), U(-math.pi, math.pi), Offset(1, LU(1e-16, 1e-3), -1)),
    cpp=False,
    note="arb_abs zeros_c",
)


def sample_theta_unit(
    r: Random, height: float = 4, gaps: LU = LU(1e-8, 0.1)
) -> tuple[int, float, float, float, float]:
    # By default, keep exp((Im z)^2 / -log|q|) representable.
    gap = gaps.sample(r)
    radius = 1 - gap
    angle = r.uniform(-math.pi, math.pi)
    return (
        r.randint(1, 4),
        r.uniform(-math.pi, math.pi),
        r.uniform(-height, height) * math.sqrt(gap),
        radius * math.cos(angle),
        radius * math.sin(angle),
    )


THETA_DOMAINS_C = (
    D(Int(1, 4), U(-4, 4), U(-4, 4), U(-0.7, 0.7), U(-0.7, 0.7), n=5000),
    D(
        sampler=sample_theta_unit,
        label="j in {1, ..., 4}, Re z and arg q in [-pi, pi], Im z in "
        "[-4, 4] sqrt(d), |q| = 1-d, d in [1e-8, 0.1] (log)",
        pretty="j ∈ {1, …, 4}, Re z and arg q ∈ [−π, π], Im z ∈ [−4, 4]√δ, "
        "|q| = 1 − δ, δ ∈ [10⁻⁸, 0.1] (log)",
        n=5000,
    ),
)
add(
    "jacobi_theta#c",
    "j re im qr qi",
    lambda j, re, im, qr, qi: r_jacobi_theta(j, mp.mpc(re, im), mp.mpc(qr, qi)),
    *THETA_DOMAINS_C,
    D(Int(1, 4), U(-2, 2), U(-2, 2), U(0, 0), LU(1e-3, 0.8, 0), n=2000),
    cpp=False,
    complex=True,
    note="arb",
)
add(
    "jacobi_theta_ln#c",
    "j re im qr qi",
    lambda j, re, im, qr, qi: r_jacobi_theta_ln(j, mp.mpc(re, im), mp.mpc(qr, qi)),
    *THETA_DOMAINS_C,
    D(
        sampler=lambda r: sample_theta_unit(r, 64, LU(1e-12, 0.1)),
        label="j in {1, ..., 4}, Re z and arg q in [-pi, pi], Im z in "
        "[-64, 64] sqrt(d), |q| = 1-d, d in [1e-12, 0.1] (log)",
        pretty="j ∈ {1, …, 4}, Re z and arg q ∈ [−π, π], Im z ∈ [−64, 64]√δ, "
        "|q| = 1 − δ, δ ∈ [10⁻¹², 0.1] (log)",
        n=5000,
    ),
    D(
        Int(1, 4),
        U(-math.pi, math.pi),
        LU(10, 1e4, 0),
        U(-0.7, 0.7),
        U(-0.7, 0.7),
        n=5000,
    ),
    cpp=False,
    complex=True,
    note="arb_abs zeros_c",
)

add(
    "dedekind_eta#c",
    "re im",
    lambda re, im: _acb(flint.acb.modular_eta, mp.mpc(re, im)),
    D(U(-0.5, 0.5), LU(1, 1e3), n=2000),
    D(U(-1e6, 1e6), LU(1e-6, 1), n=2000),
    cpp=False,
    complex=True,
    note="arb",
)


def _half_periods(g2: flint.acb, g3: flint.acb) -> tuple[flint.acb, flint.acb]:
    """Isolate all three roots independently and match the basis by root magnitude."""
    poly = flint.acb_poly([-g3, -g2, 0, 4])
    roots = poly.roots(flint.arb(2) ** -flint.ctx.prec, maxprec=4000)
    e2, e3, e1 = sorted(roots, key=abs)
    d = e1 - e3
    return (
        ((e2 - e3) / d).elliptic_k() / d.sqrt(),
        1j * ((e1 - e2) / d).elliptic_k() / d.sqrt(),
    )


def _weierstrass(name: str, z: flint.acb, g2: flint.acb, g3: flint.acb) -> flint.acb:
    w1, w3 = _half_periods(g2, g3)
    period = 2 * w1
    u, tau = z / period, w3 / w1
    if name == "p":
        return u.elliptic_p(tau) / period**2
    if name == "p_prime":
        return flint.acb_series([u, 1], 2).elliptic_p(tau)[1] / period**3
    if name == "zeta":
        return u.elliptic_zeta(tau) / period
    return u.elliptic_sigma(tau) * period


for name in ("p", "p_prime", "zeta", "sigma"):
    add(
        f"weierstrass_{name}#c",
        "re im a b c d",
        lambda re, im, a, b, c, d, name=name: _acb(
            lambda z, g2, g3: _weierstrass(name, z, g2, g3),
            mp.mpc(re, im),
            mp.mpc(a, b),
            mp.mpc(c, d),
        ),
        D(
            *[U(-1, 1)] * 6,
            pretty=nobreak("Re and Im of z, g\u2082, g\u2083", IN, U(-1, 1).pretty()),
            n=1000,
        ),
        cpp=False,
        complex=True,
        note="arb",
    )

for i in range(2):
    add(
        f"weierstrass_half_periods.{i}#c",
        "a b c d",
        lambda a, b, c, d, i=i: _acb(
            lambda g2, g3: _half_periods(g2, g3)[i], mp.mpc(a, b), mp.mpc(c, d)
        ),
        D(
            *[U(-1, 1)] * 4,
            pretty=nobreak("Re and Im of g\u2082, g\u2083", IN, U(-1, 1).pretty()),
            n=1000,
        ),
        cpp=False,
        complex=True,
        note="arb",
    )
    add(
        f"weierstrass_invariants.{i}#c",
        "a b re im",
        lambda a, b, re, im, i=i: _acb(
            lambda w1, w3: (w3 / w1).elliptic_invariants()[i] / (2 * w1) ** (4 + 2 * i),
            mp.mpc(a, b),
            mp.mpc(re, im),
        ),
        D(
            U(0.5, 0.5),
            U(0, 0),
            U(-0.25, 0.25),
            LU(0.005, 1),
            pretty="2\u03c9\u2081 = 1, Re \u03c4 \u2208 [\u22120.5, 0.5], Im \u03c4 \u2208 [0.01, 2] (log)",
            n=1000,
        ),
        cpp=False,
        complex=True,
        note="arb",
    )

add(
    "klein_invariant#c",
    "re im",
    lambda re, im: _acb(flint.acb.modular_j, mp.mpc(re, im)) / 1728,
    D(
        U(-0.5, 0.5),
        LU(0.01, 2),
        pretty="Re \u03c4 \u2208 [\u22120.5, 0.5], Im \u03c4 \u2208 [0.01, 2] (log)",
        n=1000,
    ),
    cpp=False,
    complex=True,
    note="arb",
)

section("Ellipsoidal harmonics")
H2: Final = "h\u00b2"
K2: Final = "k\u00b2"
LAME_HK = LU(1e-2, 1e2)
LAME_S = LU(1e-12, 1e3)


def lame_args(
    r: Random, n_lo: int = 0, n_hi: int = 10
) -> tuple[float, float, int, int]:
    """(h2, k2, n, p) with h2 and k2 - h2 sampled from `LAME_HK`, n in {n_lo, ..., n_hi}, and p in
    {1, ..., 2n + 1}."""
    h2 = LAME_HK.sample(r)
    n = r.randint(n_lo, n_hi)
    return h2, h2 + LAME_HK.sample(r), n, r.randint(1, 2 * n + 1)


def lame_s(r: Random, k2: float) -> float:
    """s = k (1 + t), with t sampled from `LAME_S`."""
    return math.sqrt(k2) * (1 + LAME_S.sample(r))


def lame_signs(r: Random) -> tuple[int, int]:
    return r.choice((-1, 1)), r.choice((-1, 1))


def lame_pretty(n: Int) -> str:
    return (
        f"{nobreak(H2, IN, LAME_HK.pretty())} (log), "
        f"{nobreak(f'{K2} {MINUS} {H2}', IN, LAME_HK.pretty())} (log), "
        f"{nobreak('n', IN, n.pretty())}, "
        + nobreak("p", IN, f"{{1, {ELLIPSIS}, 2n + 1}}")
    )


def lame_label(n: Int) -> str:
    return f"h2, k2 - h2 in [0.01, 100] (log), n in {n.desc()}, p in {{1, ..., 2n + 1}}"


LAME: Final = lame_pretty(Int(0, 10))
LAME_LABEL: Final = lame_label(Int(0, 10))
LAME_S_PRETTY = f"{nobreak('s', IN, f'k (1 + {LAME_S.pretty()})')} (log)"
LAME_SIGNS: Final = nobreak("signm, signn", IN, f"{{{PM}1}}")
add(
    "ellip_harm",
    "h2 k2 n p s signm signn",
    r_ellip_harm,
    D(
        sampler=lambda r: (
            *(a := lame_args(r)),
            r.uniform(0, 2 * math.sqrt(a[1])),
            *lame_signs(r),
        ),
        label=f"{LAME_LABEL}, s in [0, 2k], signm, signn in +-1",
        pretty=f"{LAME}, {nobreak('s', IN, '[0, 2k]')}, {LAME_SIGNS}",
    ),
    D(
        sampler=lambda r: (
            *(a := lame_args(r)),
            lame_s(r, a[1]),
            *lame_signs(r),
        ),
        label=f"{LAME_LABEL}, s in k (1 + [1e-12, 1e3]) (log), signm, signn in +-1",
        pretty=f"{LAME}, {LAME_S_PRETTY}, {LAME_SIGNS}",
    ),
    D(
        sampler=lambda r: (
            *(a := lame_args(r, 11, 30)),
            r.uniform(0, 2 * math.sqrt(a[1])),
            *lame_signs(r),
        ),
        label=f"{lame_label(Int(11, 30))}, s in [0, 2k], signm, signn in +-1",
        pretty=f"{lame_pretty(Int(11, 30))}, {nobreak('s', IN, '[0, 2k]')}, {LAME_SIGNS}",
        n=500,
    ),
    cpp=False,
    note="zeros_c lame",
)
add(
    "ellip_harm_2",
    "h2 k2 n p s",
    r_ellip_harm_2,
    D(
        sampler=lambda r: (*(a := lame_args(r)), lame_s(r, a[1])),
        label=f"{LAME_LABEL}, s in k (1 + [1e-12, 1e3]) (log)",
        pretty=f"{LAME}, {LAME_S_PRETTY}",
    ),
    cpp=False,
)
add(
    "ellip_normal",
    "h2 k2 n p",
    r_ellip_normal,
    D(sampler=lame_args, label=LAME_LABEL, pretty=LAME, n=2000),
    cpp=False,
)

section("Bessel functions")
negative_bessel = D(Int(-100, 100), LU(0.1, 700, -1), n=2000)
real_hankel = D(U(-50, 50), LU(1e-3, 1e3, 0), n=2000)
bessel_turning_point = D(
    sampler=lambda r: (v := r.uniform(20, 1000), v + r.uniform(-3, 3) * math.cbrt(v)),
    label="v in [20, 1000], x = v + t cbrt(v), t in [-3, 3]",
    pretty=f"{nobreak('v', IN, '[20, 1000]')}, {nobreak('x = v + t \u221bv')}, "
    + nobreak("t", IN, f"[{MINUS}3, 3]"),
    n=2000,
)
for f, r, v, x_hi, note in [
    ("bessel_j", r_jv, U(-100, 100), 1e4, "osc"),
    ("bessel_y", r_yv, U(-100, 100), 1e4, "osc"),
    ("bessel_i", r_iv, U(-100, 100), 700, ""),
    ("bessel_k", r_kv, U(0, 100), 700, ""),
    ("bessel_je", r_jv, U(-100, 100), 1e8, "osc"),
    ("bessel_ye", r_yv, U(-100, 100), 1e8, "osc"),
    ("bessel_ie", r_ie, U(-100, 100), 1e8, ""),
    ("bessel_ke", r_ke, U(0, 100), 1e8, ""),
]:
    domains = [D(U(0, 20), U(0, 50)), D(v, LU(1e-300, x_hi))]
    if f in ("bessel_j", "bessel_i", "bessel_je", "bessel_ie"):
        domains.append(negative_bessel)
    if f in ("bessel_j", "bessel_y"):
        domains.append(bessel_turning_point)
    if f == "bessel_j":
        domains += [
            D(Int(-100, 100), LU(1e-3, 100), n=2000),
            D(U(500, 700), U(450, 750), n=2000),
        ]
    add(f, "v x", r, *domains, note=note)
# The leading large-order log magnitude of K is v(log(2v/|z|) - 1).
bessel_large_order: Final = correlated(
    D(LU(100, 1000, 0), U(650, 770), U(-math.pi / 4, math.pi / 4), n=1500),
    "v L θ",
    lambda _, v, loss, theta: (
        v,
        (radius := 2 * abs(v) * math.exp(-1 - loss / abs(v))) * math.cos(theta),
        radius * math.sin(theta),
    ),
    "|z| = 2|v| exp(-1 - L/|v|)",
    "arg z = θ",
)
for f, r, note in [
    ("bessel_j#c", c_besselj, "osc_c"),
    ("bessel_y#c", c_bessely, "osc_c"),
    ("bessel_i#c", c_besseli, ""),
    ("bessel_k#c", c_besselk, ""),
    ("hankel_1#c", c_hankel1, ""),
    ("hankel_2#c", c_hankel2, ""),
    ("hankel_1e", c_hankel1e, ""),
    ("hankel_2e", c_hankel2e, ""),
    ("bessel_je#c", c_besselje, "osc_cz"),
    ("bessel_ye#c", c_besselye, "osc_cz"),
    ("bessel_ie#c", c_besselie, ""),
    ("bessel_ke#c", c_besselke, ""),
]:
    extra: tuple[Domain, ...] = ()
    if f.startswith(("bessel_i", "bessel_k")):
        extra = (bessel_large_order,)
    elif f == "hankel_1#c":
        extra = (D(U(0, 10), U(-10, 10), U(665, 700), n=2000),)
    elif f == "hankel_2#c":
        extra = (D(U(0, 10), U(-10, 10), U(-700, -665), n=2000),)
    add(
        f,
        "v re im",
        r,
        D(U(-20, 20), U(-50, 50), U(-50, 50), n=5000),
        *extra,
        complex=True,
        note=note,
    )
    if f.startswith("hankel_"):
        add(
            f"{f.removesuffix('#c')}#real",
            "v x",
            lambda v, x, r=r: r(v, x, 0),
            D(Int(-2, 2), LU(0.5, 20, 0), n=2000),
            real_hankel,
            cpp=False,
            complex=True,
        )
    if f in ("hankel_1#c", "hankel_2#c"):
        add(
            f"{f.removesuffix('#c')}#parts",
            "v x",
            lambda v, x, r=r: r(v, x, 0),
            D(U(0.5, 50), LU(0.01, 50), n=2000),
            cpp=False,
            complex=True,
            componentwise=True,
        )
add(
    "wright_bessel",
    "a b x",
    r_wright_bessel,
    D(U(0, 5), U(0, 5), U(0, 100), n=2000),
    D(LU(1e-6, 1e-3), U(0, 1), LU(0.1, 100), n=2000),
    timeout=60,
)
add(
    "log_wright_bessel",
    "a b x",
    r_log_wright_bessel,
    D(U(0, 5), U(0, 5), LU(1e-3, 1e3), n=2000),
    D(LU(1e-6, 1e-3), U(0, 1), LU(0.1, 100), n=2000),
    timeout=60,
    note="zeros_c",
)
for f, r in [("iv_ratio", r_iv_ratio), ("iv_ratio_c", r_iv_ratio_c)]:
    add(f, "v x", r, D(U(0.5, 20), U(0, 50)), D(LU(0.5, 1e4), LU(1e-300, 1e4)))
add(
    "iv_ratioinv",
    "v r",
    r_iv_ratioinv,
    D(U(0.5, 20), U(0, 1), n=2000),
    D(
        sampler=lambda rng: (LU(20, 1e4).sample(rng), 1 - 2.0 ** -rng.randint(4, 52)),
        label="v in [20, 1e4] (log), r = 1 - 2^-k, k in {4, ..., 52}",
        pretty=f"{nobreak('v', IN, '[20, 10\u2074]')} (log), "
        + nobreak(f"r = 1 {MINUS} 2\u207b\u1d4f (k {IN} {{4, {ELLIPSIS}, 52}})"),
        n=2000,
    ),
    D(LU(20, 1e4), LU(1e-300, 1e-3), n=2000),
    note="inv",
)
for i, r in enumerate([r_lmbda, r_lmbdap]):
    add(
        f"jahnke_emden_lambda.{i}",
        "v x",
        r,
        D(U(0, 20), U(0, 50)),
        D(U(0, 100), LU(1e-300, 1e4)),
        D(Int(0, 100), LU(1e-300, 1e4)),
        note="lmbda",
    )
add(
    "bessel_i_ln",
    "v x",
    r_bessel_i_ln,
    D(U(0, 20), U(0, 50)),
    D(LU(20, 1e4), LU(1e-300, 10)),
    D(LU(20, 1e4), LU(10, 1e5)),
    D(U(0, 50), LU(700, 1e300)),
    D(U(-51, -50), LU(1e-300, 100)),
    correlated(
        D(Int(1, 50), LU(1e-12, 0.25, 0), LU(0.1, 100), n=1500),
        "j d x",
        lambda _, j, d, x: (-j + d, x),
        "v = -j + d",
    ),
    cpp=False,
    note="arb",
)

add(
    "bessel_k_ln",
    "v x",
    r_bessel_k_ln,
    D(U(0, 50), U(0, 50)),
    D(U(-50, 50), LU(5e-324, 1)),
    D(LU(50, 1e4), LU(5e-324, 10)),
    D(LU(50, 1e4), LU(10, 1e5)),
    D(U(0, 50), LU(700, 1e300)),
    D(LU(50, 1e4), LU(1e5, 1e300)),
    cpp=False,
    note="arb",
)


def bessel_sequence_domains(f: str, *, real: bool) -> tuple[Domain, ...]:
    def transform(_: Random, v: float, t: float, *tail: float) -> tuple[float, ...]:
        return (v, -t * v, *tail)

    wide = (U(1, 150),) if real else (U(-50, 50), U(-50, 50))
    long_args = "v x i" if real else "v re im i"
    long = D(U(0, 20), *wide, Int(0, 99), n=1000)
    long.pretty_label = f"{nobreak('N = 100')}<br>{long.pretty(long_args.split())}"
    domains = [long]
    imag = () if real else (U(-0.5, 0.5),)
    args = "v t i" if real else "v t im i"
    lengths = (1, 8) if f == ("bessel_j_seq" if real else "bessel_k_seq") else (8,)
    for length in lengths:
        domain = correlated(
            D(
                U(-6.75, -0.25),
                U(0.5, 2),
                *imag,
                Int(0, length - 1),
                n=300,
                call=f"{f}.{length}",
            ),
            args,
            transform,
            f"N = {length}",
            f"{'x' if real else 'Re z'} = t |v|",
        )
        if length == 1:
            domain.pretty_label = domain.pretty_label.removesuffix(
                nobreak("i", IN, Int(0, 0).pretty())
            ) + nobreak("i = 0")
        domains.append(domain)
    if not real and f == "bessel_k_seq":
        kscl = D(U(0, 60), U(660, 700), U(-10, 10), Int(0, 7), n=1000, call=f"{f}.8")
        kscl.pretty_label = f"{nobreak('N = 8')}<br>{kscl.pretty(long_args.split())}"
        domains.append(kscl)
    elif not real and f == "bessel_i_seq":
        olver = D(U(150, 300), U(1, 50), U(1, 50), Int(0, 7), n=1000, call=f"{f}.8")
        olver.pretty_label = f"{nobreak('N = 8')}<br>{olver.pretty(long_args.split())}"
        domains.append(olver)
    return tuple(domains)


section("Bessel and Hankel sequences", 3)
for kind, family in (
    ("j", "bessel_j"),
    ("y", "bessel_y"),
    ("i", "bessel_i"),
    ("k", "bessel_k"),
    ("h1", "hankel_1"),
    ("h2", "hankel_2"),
):
    for scaled in (False, True):
        f = f"{family}{'e' if scaled else ''}_seq"
        note = "arb bessel_seq_osc" if kind in ("j", "y") else "arb"
        add(
            f,
            "v re im i",
            lambda v, re, im, i, kind=kind, scaled=scaled: c_bessel_seq(
                kind, scaled, v, re, im, i
            ),
            *bessel_sequence_domains(f, real=False),
            cpp=False,
            complex=True,
            note=note,
        )
        add(
            f"{f}#real",
            "v x i",
            lambda v, x, i, kind=kind, scaled=scaled: c_bessel_seq(
                kind, scaled, v, x, 0, i
            ),
            *bessel_sequence_domains(f, real=True),
            cpp=False,
            complex=kind in ("h1", "h2"),
            note=note,
        )

section("Zeros of Bessel functions", 3)
for i in range(4):
    add(
        f"bessel_zeros.{i}",
        "v k",
        lambda v, k, i=i: _bessel_zero(i, v, k),
        D(Int(0, 100), Int(1, ZEROS_N), n=1000),
        note="zeros_n",
    )
for i in range(4):
    add(
        f"bessel_zeros.{i}#real",
        "v k",
        lambda v, k, i=i: _bessel_zero_real(i, v, k),
        D(U(0, 100), Int(1, 50), n=100, call=f"bessel_zeros_real.{i}"),
        cpp=False,
        note="arb",
    )
for i in range(4):
    add(
        f"bessel_j_jprime_zeros.{i}",
        "N k",
        lambda nt, k, i=i: r_jnjnp(i, nt, k),
        D(
            sampler=lambda r: (nt := 100 * r.randint(1, 12), r.randint(1, nt)),
            label="N in {100, 200, ..., 1200}, k in {1, ..., N}",
            pretty=f"{nobreak('N', IN, f'{{100, 200, {ELLIPSIS}, 1200}}')}, "
            + nobreak("k", IN, f"{{1, {ELLIPSIS}, N}}"),
            n=1000,
        ),
        timeout=120,  # the first call per process finds all zeros
        note="jnjnp",
    )
for kind, f in enumerate(["y0", "y1", "y1_prime"]):
    for i in range(2):
        add(
            f"bessel_{f}_zeros.{i}",
            "c k",
            lambda c, k, i=i, kind=kind: _y_zero(i, kind, c, k),
            *(
                D(
                    Int(c, c),
                    Each(1, ZEROS_N),
                    n=ZEROS_N,
                    label=f"{label}, k in each of {{1, ..., {ZEROS_N}}}",
                    pretty=f"{label}, {nobreak('k', IN, Int(1, ZEROS_N).pretty())}",
                )
                for c, label in enumerate(["real", "complex"])
            ),
            complex=True,
            note="zeros_n y_zeros",
        )

section("Faster versions of common Bessel functions", 3)
for f, r in [("j0", r_j0), ("j1", r_j1), ("y0", r_y0), ("y1", r_y1)]:
    add(f"bessel_{f}", "x", r, D(U(0, 30)), D(LU(1e-300, 1e8)), note="osc")
for f, r in [("i0", r_i0), ("i1", r_i1)]:
    add(f"bessel_{f}", "x", r, D(U(-30, 30)), D(LU(1e-300, 700)))
for f, r in [("k0", r_k0), ("k1", r_k1)]:
    add(f"bessel_{f}", "x", r, D(U(0, 30)), D(LU(1e-300, 700)))
for f, r in [("i0e", r_i0e), ("i1e", r_i1e)]:
    add(f"bessel_{f}", "x", r, D(U(-30, 30)), D(LU(1e-300, 1e300, 0)))
for f, r in [("k0e", r_k0e), ("k1e", r_k1e)]:
    add(f"bessel_{f}", "x", r, D(U(0, 30)), D(LU(1e-300, 1e300)))

section("Integrals of Bessel functions", 3)
overflow_hi = {"it1i0k0.0": 713.9, "it2i0k0.0": 720.4}
for f, r, hi in [
    ("it1j0y0.0", r_itj0, 1e4),
    ("it1j0y0.1", _osc_ity0, 1e4),
    ("it2j0y0.0", r_it2j0, 1e4),
    ("it2j0y0.1", r_it2y0, 1e3),
    ("it1i0k0.0", r_iti0, 700),
    ("it1i0k0.1", r_itk0, 700),
    ("it2i0k0.0", r_it2i0, 700),
    ("it2i0k0.1", r_it2k0, 700),
]:
    domains = [D(U(0, 30)), D(LU(1e-300, hi))]
    if f in overflow_hi:
        domains.append(D(U(708, overflow_hi[f])))
    add(
        f,
        "x",
        r,
        *domains,
        note="zeros_c" if f[-1] == "1" else "",
    )
add(
    "besselpoly",
    "a lambda v",
    _osc_besselpoly,
    D(U(0, 10), U(0, 10), U(0, 10)),
    D(U(200, 400), U(0.5, 5), U(500, 600), n=1000),
    note="zeros_c",
)

section("Derivatives of Bessel functions", 3)
for f, r in [("j", r_jvp), ("y", r_yvp), ("i", r_ivp), ("k", r_kvp)]:
    domains = [D(U(0, 20), U(0, 50), Int(1, 3))]
    if f in "ji":
        domains.append(D(*negative_bessel.dists, Int(1, 3), n=negative_bessel.n))
        domains.append(D(LU(1e-10, 1e-4), U(0.1, 10), Int(1, 3), n=2000))
    add(
        f"bessel_{f}_prime",
        "v x n",
        r,
        *domains,
        cpp=False,
        note="osc" if f in "jy" else "",
    )
add(
    "bessel_k_dv",
    "v x",
    r_bessel_k_dv,
    D(LU(1e-3, 100, 0), LU(1e-3, 1e3)),
    D(LU(0.1, 10), LU(1e-2, 50)),
    cpp=False,
    note="arb",
)
for f, r in [("j", c_jvp), ("y", c_yvp), ("i", c_ivp), ("k", c_kvp)]:
    add(
        f"bessel_{f}_prime#c",
        "v re im n",
        r,
        D(U(-20, 20), U(-50, 50), U(-50, 50), Int(1, 3), n=5000),
        complex=True,
        cpp=False,
        note="osc_cz" if f in "jy" else "",
    )
for f, r in [("hankel_1_prime", c_hankel1p), ("hankel_2_prime", c_hankel2p)]:
    add(
        f,
        "v re im n",
        r,
        D(U(-20, 20), U(-50, 50), U(-50, 50), Int(1, 3), n=5000),
        complex=True,
        cpp=False,
    )
    add(
        f"{f}#real",
        "v x n",
        lambda v, x, n, r=r: r(v, x, 0, n),
        D(Int(-2, 2), LU(0.5, 20, 0), Int(1, 3), n=2000),
        D(*real_hankel.dists, Int(1, 3), n=real_hankel.n),
        D(U(130, 160), U(-1, 1), Int(1, 2), n=2000),
        cpp=False,
        complex=True,
    )

section("Spherical Bessel functions", 3)
sph_turning_inputs = (Int(20, 10000), U(-3, 3))
sph_turning: Final = correlated(
    D(*sph_turning_inputs, n=1000, note="sph_arb"),
    "n t",
    lambda _, n, t: (n, n + t * math.cbrt(n)),
    "x = n + t ∛n",
)
sph_turning_complex: Final = correlated(
    D(*sph_turning_inputs, U(-1, 1), n=1000, note="sph_arb"),
    "n t im",
    lambda _, n, t, im: (n, n + t * math.cbrt(n), im),
    "Re z = n + t ∛n",
)
for f, r, rp in [("j", r_sph_j, r_sph_jp), ("y", r_sph_y, r_sph_yp)]:
    for g, ref in [(f"sph_bessel_{f}", r), (f"sph_bessel_{f}_prime", rp)]:
        add(
            g,
            "n x",
            ref,
            D(Int(0, 50), U(0, 50)),
            D(Int(0, 100), LU(1e-300, 1e4)),
            sph_turning,
            note="osc_sph",
        )
for f, r, rp in [("i", r_sph_i, r_sph_ip), ("k", r_sph_k, r_sph_kp)]:
    for g, ref in [(f"sph_bessel_{f}", r), (f"sph_bessel_{f}_prime", rp)]:
        add(
            g,
            "n x",
            ref,
            D(Int(0, 50), U(0, 50)),
            D(Int(0, 100), LU(1e-300, 700)),
            sph_turning,
        )
# j and y grow like e^|Im z|, and i and k like e^|Re z|, which overflows beyond 700
for f, b, (re, im) in [
    ("j", mp.besselj, (1e4, 700)),
    ("y", mp.bessely, (1e4, 700)),
    ("i", mp.besseli, (700, 1e4)),
    ("k", mp.besselk, (700, 1e4)),
]:
    for d in [False, True]:
        domains = [
            D(Int(0, 50), U(-50, 50), U(-50, 50), n=5000),
            D(Int(0, 100), LU(1e-300, re, 0), LU(1e-300, im, 0), n=5000),
        ]
        if f == "j" and not d:
            domains.append(D(Int(0, 30), LU(1e15, 1e20), Int(0, 0), n=2000))
        add(
            f"sph_bessel_{f}{'_prime' if d else ''}#c",
            "n re im",
            lambda n, re, im, b=b, d=d: _csph(
                b, n, re, im, d, b in (mp.besselj, mp.bessely)
            ),
            *domains,
            sph_turning_complex,
            complex=True,
            note="osc_sph_c" if f in "jy" else "zeros_c" if f == "i" else "",
        )

section("Riccati-Bessel functions", 3)
for f, r, rp in [("j", r_riccati_j, r_riccati_jp), ("y", r_riccati_y, r_riccati_yp)]:
    for i, ref in enumerate([r, rp]):
        add(
            f"riccati_{f}.{i}",
            "n x",
            ref,
            D(Int(0, 100), U(0, 50)),
            D(Int(0, 100), LU(1e-300, 1e4)),
            note="riccati",
        )

section("Struve and related functions")
add(
    "struve_h",
    "v x",
    r_struve_h,
    D(U(0, 10), U(0, 50)),
    D(U(-50, 50), LU(1e-300, 1e3)),
    D(Int(-10, 10), U(-20, -0.1), n=2000),
    note="osc",
    timeout=60,
)
add(
    "struve_l",
    "v x",
    r_struve_l,
    V_NEAR_HALF_INT,
    D(Int(-10, 10), U(-20, -0.1), n=2000),
    timeout=60,
)
add("itstruve0", "x", r_itstruve0, D(U(0, 30)), D(LU(1e-300, 1e4)))
add("it2struve0", "x", r_it2struve0, D(U(0, 30)), D(LU(1e-300, 1e4)))
add("itmodstruve0", "x", r_itmodstruve0, D(U(0, 30)), D(LU(1e-300, 700)))
for name, ref in [("anger_j", r_anger_j), ("weber_e", r_weber_e)]:
    add(
        name,
        "v x",
        ref,
        D(U(-10, 10), U(-10, 10), n=2000),
        D(U(-10, 10), LU(10, 1e3), n=2000),
        D(U(-50, 50), U(0, 50), n=2000),
        D(U(-500, 500), U(0, 500), n=2000),
        cpp=False,
        note="osc",
        timeout=60,
    )


for name, ref in [("lommel_s1", r_lommel_s1), ("lommel_s2", r_lommel_s2)]:
    add(
        name,
        "mu nu x",
        ref,
        D(U(-10, 10), U(-10, 10), LU(1e-3, 32), n=1000),
        D(U(-10, 10), U(-10, 10), LU(32, 1e3), n=1000),
        cpp=False,
    )


def lommel_domain(region: str) -> Domain:
    def sample(rng: Random) -> tuple[int, float, float]:
        n = rng.choice((*range(-3, 7), 10, 25, 50))
        draw = LU(1e-3, 1e3).sample
        z = draw(rng)
        if region == "0.5 <= w/z <= 2":
            w = z * LU(0.5, 2).sample(rng)
        else:
            w, z = sorted((draw(rng), z), reverse=region == "w > z")
        return n, w, z

    args = "z" if "/" in region else "w, z"
    return D(
        sampler=sample,
        n=1000,
        label=f"n in {{-3,...,6,10,25,50}}, {args} in [1e-3, 1e3] (log), {region}",
        pretty=nobreak("n", IN, "{−3, …, 6, 10, 25, 50}")
        + f", {nobreak(args, IN, LU(1e-3, 1e3).pretty())} (log), "
        + region.replace("<=", "≤"),
    )


for name, ref in [("lommel_u", r_lommel_u), ("lommel_v", r_lommel_v)]:
    add(
        name,
        "n w z",
        ref,
        *(lommel_domain(region) for region in ("w < z", "w > z", "0.5 <= w/z <= 2")),
        cpp=False,
    )

section("Continuous distributions")

section("Beta", 3)
add(
    "btdtria",
    "p b x",
    r_btdtria,
    D(U(0, 1), LU(1e-2, 100), U(0, 1), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "btdtrib",
    "a p x",
    r_btdtrib,
    D(LU(1e-2, 100), U(0, 1), U(0, 1), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)

section("F", 3)
for f, r in [("fdtr", r_fdtr), ("fdtrc", r_fdtrc)]:
    add(f, "a b x", r, D(LU(1e-3, 1e6), LU(1e-3, 1e6), LU(1e-30, 1e30)), timeout=60)
add(
    "fdtri",
    "a b y",
    r_fdtri,
    D(LU(1e-3, 1e3), LU(1e-3, 1e3), U(0, 1), n=2000),
    D(TailInt(fractional=True), TailInt(fractional=True), TailProbability(), n=2000),
    timeout=120,
    note="inv",
)
add(
    "fdtridfd",
    "a p x",
    r_fdtridfd,
    # for x < 1, fdtr can have a maximum in b, and two roots
    root_domain(
        "fdtr",
        r_fdtr,
        "a p x",
        {"a": LU(1e-2, 1e3), "b": LU(1e-2, 1e3), "x": LU(1, 1e3)},
    ),
    cpp=False,
    timeout=120,
    note="inv root",
)

section("Noncentral F", 3)
add(
    "ncfdtr",
    "a b nc x",
    r_ncfdtr,
    D(LU(1e-2, 1e3), LU(1e-2, 1e3), LU(1e-3, 1e3), LU(1e-3, 1e3), n=2000),
    D(
        sampler=lambda r: (
            2,
            2,
            nc := LU(1e4, 1e9).sample(r),
            nc * LU(0.1, 10).sample(r),
        ),
        label="a = b = 2, nc in [1e4, 1e9] (log), x/nc in [0.1, 10] (log)",
        pretty=f"{nobreak('a = b = 2')}, {nobreak('nc', IN, LU(1e4, 1e9).pretty())} (log), "
        + f"{nobreak('x/nc', IN, LU(0.1, 10).pretty())} (log)",
        n=2000,
    ),
    cpp=False,
    timeout=120,
)
add(
    "ncfdtri",
    "a b nc p",
    r_ncfdtri,
    D(LU(1e-2, 1e3), LU(1e-2, 1e3), LU(1e-3, 1e3), U(0, 1), n=500),
    cpp=False,
    timeout=120,
    note="inv",
)
NCF = {"a": LU(1e-2, 1e3), "b": LU(1e-2, 1e3), "nc": LU(1e-3, 100), "x": LU(1e-2, 100)}
add(
    "ncfdtridfd",
    "a p nc x",
    r_ncfdtridfd,
    # for x < 1 + nc/a, ncfdtr can have a maximum in b, and two roots
    root_domain(
        "ncfdtr",
        _ncfdtr_series,
        "a p nc x",
        NCF | {"x": LU(1, 1e3)},
        where=("x >= 1 + nc/a", lambda a, b, nc, x: x >= 1 + nc / a),
        unique=True,
    ),
    cpp=False,
    timeout=300,
    note="inv root",
)
add(
    "ncfdtridfn",
    "p b nc x",
    r_ncfdtridfn,
    root_domain("ncfdtr", _ncfdtr_series, "p b nc x", NCF),
    cpp=False,
    timeout=300,
    note="inv root",
)
add(
    "ncfdtrinc",
    "a b p x",
    r_ncfdtrinc,
    # (ncfdtr decreases in nc, a Poisson mixture of I_y(a/2 + j, b/2), which decrease in j)
    root_domain("ncfdtr", _ncfdtr_series, "a b p x", NCF, unique=True),
    root_domain(
        "ncfdtr",
        _ncfdtr_series,
        "a b p x",
        {"a": U(2, 2), "b": U(2, 2), "nc": LU(0.01, 10**1.2), "x": LU(10**2.4, 1e14)},
        p_max=("p < x/(1 + x)", lambda a, b, nc, x: x / (1 + x)),
        unique=True,
    ),
    cpp=False,
    timeout=120,
    note="inv",
)

section("Gamma", 3)


def gamma_trans(r: Random) -> tuple[float, float, float]:
    """(a, b, x) with a in [1e-5, 1e5], b in [10, 1e8] (log), and ax in b +- 6 sqrt(b)."""
    a, b = 10 ** r.uniform(-5, 5), 10 ** r.uniform(1, 8)
    return a, b, max(0.0, b + r.uniform(-6, 6) * b**0.5) / a


for f, r in [("gdtr", r_gdtr), ("gdtrc", r_gdtrc)]:
    add(
        f,
        "a b x",
        r,
        D(LU(1e-3, 1e3), LU(1e-3, 1e3), LU(1e-3, 1e3), n=5000),
        D(
            sampler=gamma_trans,
            label="a in [1e-5, 1e5] (log), b in [10, 1e8] (log), ax in b +- 6 sqrt(b)",
            pretty=f"{nobreak('a', IN, LU(1e-5, 1e5).pretty())} (log), "
            + f"{nobreak('b', IN, LU(10, 1e8).pretty())} (log), {nobreak('ax', IN, f'b {PM} 6{SQRT}b')}",
            n=2000,
        ),
        D(LU(1e-250, 1e-160), U(0.1, 0.9), LU(1e-160, 1e-100), n=2000),
        timeout=60,
    )
add(
    "gdtria",
    "p b x",
    r_gdtria,
    D(U(0, 1), LU(1e-2, 1e2), LU(1e-2, 1e2), n=2000),
    timeout=120,
    note="inv",
)
add(
    "gdtrib",
    "a p x",
    r_gdtrib,
    D(LU(1e-2, 1e2), U(0, 1), LU(1e-2, 1e2), n=2000),
    timeout=120,
    note="inv",
)
add(
    "gdtrix",
    "a b p",
    r_gdtrix,
    D(LU(1e-2, 1e2), LU(1e-2, 1e2), U(0, 1), n=2000),
    D(LU(1e-2, 1e2), TailInt(fractional=True), TailProbability(), n=2000),
    timeout=120,
    note="inv",
)

section("Generalized hyperbolic", 3)


def gh_sampler(r: Random) -> tuple[float, float, float, float]:
    a = 10 ** r.uniform(-2, 2)
    return r.uniform(-10, 10), r.uniform(-5, 5), a, a * r.uniform(-0.99, 0.99)


def gh_near_boundary(x_max: float, n: int = 2000) -> Domain:
    x_dist, p_dist, a_dist = U(-x_max, x_max), U(-5, 5), LU(1e-2, 100)

    def sample(r: Random) -> tuple[float, float, float, float]:
        x, p, a = x_dist.sample(r), p_dist.sample(r), a_dist.sample(r)
        k = r.randint(1, 40)
        return x, p, a, r.choice((-1, 1)) * a * (1 - 2.0**-k)

    return D(
        sampler=sample,
        label=f"x in {x_dist.desc()}, p in {p_dist.desc()}, a in {a_dist.desc()}, "
        + "|b/a| = 1 - 2^-k, k in {1, ..., 40}",
        pretty=f"{nobreak('x', IN, x_dist.pretty())}, {nobreak('p', IN, p_dist.pretty())}, "
        + f"{nobreak('a', IN, a_dist.pretty())} (log), "
        + f"{nobreak('|b/a|', '=', '1', MINUS, '2\u207b\u1d4f')}, "
        + nobreak("k", IN, Int(1, 40).pretty()),
        n=n,
    )


def gh_inner(n: int = 10000) -> Domain:
    x_dist, p_dist, a_dist = U(-10, 10), U(-5, 5), LU(1e-2, 100)
    return D(
        sampler=gh_sampler,
        label="x in [-10, 10], p in [-5, 5], a in [1e-2, 100] (log), b in a [-0.99, 0.99]",
        pretty=f"{nobreak('x', IN, x_dist.pretty())}, {nobreak('p', IN, p_dist.pretty())}, "
        + f"{nobreak('a', IN, a_dist.pretty())} (log), {nobreak('b', IN, 'a [' + MINUS + '0.99, 0.99]')}",
        n=n,
    )


for f, r in [
    ("genhyperbolic_pdf", r_genhyperbolic_pdf),
    ("genhyperbolic_logpdf", r_genhyperbolic_logpdf),
]:
    add(
        f,
        "x p a b",
        r,
        gh_inner(),
        gh_near_boundary(1000 if "log" in f else 10),
        note="zeros_c" if "log" in f else "",
    )

for f in ("genhyperbolic_cdf", "genhyperbolic_sf"):
    add(
        f,
        "x p a b",
        lambda x, p, a, b, f=f: _arb(f, x, p, a, b),
        gh_inner(1000),
        gh_near_boundary(10, 500),
        cpp=False,
    )

section("Generalized inverse Gaussian", 3)
for f, r in [
    ("geninvgauss_pdf", r_geninvgauss_pdf),
    ("geninvgauss_logpdf", r_geninvgauss_logpdf),
]:
    domains = [D(LU(1e-3, 1e3), U(-10, 10), LU(1e-3, 1e3))]
    if "log" in f:
        domains.append(D(LU(1e-300, 1e300), U(-10, 10), LU(1e-3, 1e3), n=2000))
    add(f, "x p b", r, *domains, note="zeros_c" if "log" in f else "")
for f in ("geninvgauss_cdf", "geninvgauss_sf"):
    add(
        f,
        "x p b",
        lambda x, p, b, f=f: _arb(f, x, p, b),
        D(LU(1e-3, 1e3), U(-10, 10), LU(1e-3, 1e3), n=1000),
        cpp=False,
    )

section("Noncentral t", 3)
add(
    "nctdtr",
    "nu nc t",
    r_nctdtr,
    D(LU(1e-2, 1e3), U(-10, 10), U(-20, 20), n=1000),
    # `t < 0 < nc`, where the reference cancels
    D(LU(1e-2, 1e3), U(0, 10), U(-20, 0), n=500),
    cpp=False,
    timeout=120,
)
add(
    "nctdtrit",
    "nu nc p",
    r_nctdtrit,
    D(LU(1e-2, 1e3), U(-10, 10), U(0, 1), n=500),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "nctdtridf",
    "p nc t",
    r_nctdtridf,
    root_domain(
        "nctdtr",
        r_nctdtr,
        "p nc t",
        {"nu": LU(1e-2, 1e3), "nc": U(-10, 10), "t": U(-20, 20)},
    ),
    cpp=False,
    timeout=300,
    note="inv root",
)
add(
    "nctdtrinc",
    "nu p t",
    r_nctdtrinc,
    D(LU(1e-2, 1e3), U(0, 1), U(-20, 20), n=500),
    cpp=False,
    timeout=300,
    note="inv",
)

section("Normal", 3)
add("ndtr", "x", r_ndtr, D(U(-10, 10)), D(LU(1e-300, 38, 0)))
add("ndtri", "p", r_ndtri, D(U(0, 1)), D(LU(1e-300, 0.5)))
add("log_ndtr", "x", r_log_ndtr, D(U(-20, 6)), D(LU(1e-300, 1e10, 0)))
for f, r in [("ndtr", c_ndtr), ("log_ndtr", c_log_ndtr)]:
    add(f"{f}#c", "re im", _c(r), CZ, *ERF_STRIPS, complex=True)
add("ndtri_exp", "y", r_ndtri_exp, D(U(-20, 0)), D(LU(1e-300, 1e300, -1)))
add(
    "nrdtrimn",
    "p std x",
    r_nrdtrimn,
    D(U(0, 1), LU(1e-3, 1e3), U(-10, 10)),
    note="zeros_c",
)
add("nrdtrisd", "mean p x", r_nrdtrisd, D(U(-10, 10), U(0, 1), U(-10, 10)))
add(
    "owens_t",
    "h a",
    r_owens_t,
    D(U(-5, 5), U(-5, 5)),
    D(LU(1e-5, 40, 0), LU(1e-5, 1e3, 0)),
)

section("Student's t", 3)
add(
    "stdtr",
    "nu t",
    r_stdtr,
    D(LU(1e-3, 1e3), U(-10, 10)),
    D(LU(1e-3, 1e12), LU(1e-300, 1e300, 0)),
    cpp=False,
    timeout=60,
)
add(
    "stdtri",
    "nu p",
    r_stdtri,
    D(LU(1e-3, 1e3), U(0, 1), n=2000),
    D(LU(1e3, 1e20), U(0, 1), n=2000),
    D(LU(1001, 1e7), U(1e-6, 0.5), n=2000),
    D(LU(1, 1e20), LU(1e-323, 1e-10), n=2000),
    D(TailInt(fractional=True), TailProbability(), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "stdtridf",
    "p t",
    r_stdtridf,
    root_domain(
        "stdtr", r_stdtr, "p t", {"nu": LU(1e-2, 1e3), "t": LU(1e-2, 10, 0)}, n=2000
    ),
    D(LU(5e-324, 2e-308), U(-45, -39), n=500),
    cpp=False,
    timeout=120,
    note="inv root",
)

section("Chi square", 3)
for f, r in [("chdtr", r_chdtr), ("chdtrc", r_chdtrc)]:
    add(
        f,
        "v x",
        r,
        D(LU(1e-3, 1e3), LU(1e-3, 1e3), n=5000),
        D(
            sampler=lambda r: (
                v := 10 ** r.uniform(1, 8),
                max(0.0, v + r.uniform(-6, 6) * (2 * v) ** 0.5),
            ),
            label="v in [10, 1e8] (log), x in v +- 6 sqrt(2v)",
            pretty=f"{nobreak('v', IN, LU(10, 1e8).pretty())} (log), {nobreak('x', IN, f'v {PM} 6{SQRT}(2v)')}",
            n=2000,
        ),
        timeout=60,
    )
add(
    "chdtri",
    "v y",
    r_chdtri,
    D(LU(1e-3, 1e3), U(0, 1), n=2000),
    D(TailInt(fractional=True), TailProbability(), n=2000),
    timeout=120,
    note="inv",
)
add(
    "chdtriv",
    "p x",
    r_chdtriv,
    D(U(0, 1), LU(1e-3, 1e3), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)

section("Noncentral chi square", 3)


def chndtr_mean_pm_sigma(r: Random) -> tuple[float, float, float]:
    """(x, v, nc) with v in [1e-3, 1e4], nc in [1, 1e4] (log), and x > 0 in mu +- 10 sigma: the
    transition region and its tails."""
    while True:
        v, nc = 10 ** r.uniform(-3, 4), 10 ** r.uniform(0, 4)
        mu, sigma = v + nc, (2 * (v + 2 * nc)) ** 0.5
        x = mu + r.uniform(-10, 10) * sigma
        if x > 0:
            return x, v, nc


add(
    "chndtr",
    "x v nc",
    r_chndtr,
    D(LU(1e-3, 1e3), LU(1e-3, 1e3), LU(1e-3, 1e3), n=2000),
    D(
        sampler=chndtr_mean_pm_sigma,
        label="v in [1e-3, 1e4], nc in [1, 1e4] (log), x in mu +- 10 sigma (x > 0)",
        pretty=f"{nobreak('v', IN, LU(1e-3, 1e4).pretty())}, "
        + f"{nobreak('nc', IN, LU(1, 1e4).pretty())} (log), "
        + nobreak("x", IN, f"{MU} {PM} 10{SIGMA}")
        + " (x > 0)",
        n=1000,
    ),
    cpp=False,
    timeout=120,
    note="ncx2",
)


def chndtridf_args(r: Random) -> tuple[float, float, float]:
    """(x, p, nc) with x in [1e-3, 1e3], nc in [1e-3, 30] (log), and p in [0, exp(-nc / 2)],
    below the CDF at df = 0, so that there is a root."""
    x, nc = 10 ** r.uniform(-3, 3), 10 ** r.uniform(-3, math.log10(30))
    return x, r.uniform(0, 1) * math.exp(-nc / 2), nc


def chndtrinc_args(r: Random) -> tuple[float, float, float]:
    """(x, v, p) with x, v in [1e-3, 1e3] (log), and p in (0, chdtr(v, x)], below the CDF at
    nc = 0, so that there is a finite root."""
    while True:
        x, v = 10 ** r.uniform(-3, 3), 10 ** r.uniform(-3, 3)
        p = r.uniform(0, 1) * float(
            require_mpf(mp.gammainc(v / 2, 0, x / 2, regularized=True))
        )
        if p > 0:
            return x, v, p


add(
    "chndtri",
    "p v nc",
    r_chndtri,
    D(U(0, 1), LU(1e-3, 1e3), LU(1e-3, 1e3), n=500),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "chndtridf",
    "x p nc",
    r_chndtridf,
    D(
        sampler=chndtridf_args,
        label="x in [1e-3, 1e3], nc in [1e-3, 30] (log), p in [0, exp(-nc/2)]",
        pretty=f"{nobreak('x', IN, LU(1e-3, 1e3).pretty())}, "
        + f"{nobreak('nc', IN, LU(1e-3, 30).pretty())} (log), "
        + nobreak("p", IN, "[0, e^(\u2212nc/2)]"),
        n=500,
    ),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "chndtrinc",
    "x v p",
    r_chndtrinc,
    D(
        sampler=chndtrinc_args,
        label="x, v in [1e-3, 1e3] (log), p in (0, chdtr(v, x)]",
        pretty=f"{nobreak('x, v', IN, LU(1e-3, 1e3).pretty())} (log), "
        + nobreak("p", IN, "(0, chdtr(v, x)]"),
        n=500,
    ),
    root_domain(
        "chndtr",
        _chndtr_series,
        "x v p",
        {"x": U(35, 76), "v": U(2, 2), "nc": U(0.01, 2)},
        p_max=("p < 1 - exp(-x/2)", lambda x, v, nc: -mp.expm1(-x / 2)),
        # (chndtr decreases in nc, a Poisson mixture of P(v/2 + j, x/2), which decrease in j)
        unique=True,
    ),
    cpp=False,
    timeout=120,
    note="inv",
)


def r_mannwhitneyu(m: SupportsInt, n: SupportsInt, u: mp.mpf) -> mp.mpf:
    m, n = sorted((int(m), int(n)))
    k = math.floor(u)
    if k < 0:
        return mp.mpf(0)
    if k >= m * n:
        return mp.mpf(1)
    other = m * n - k - 1
    limit = min(k, other)

    # Keep integer coefficients, expanding each denominator before its numerator.
    counts = [1] + [0] * limit
    for i in range(1, min(m, limit) + 1):
        for j in range(i, limit + 1):
            counts[j] += counts[j - i]
        for j in range(limit, n + i - 1, -1):
            counts[j] -= counts[j - n - i]
    tail, total = sum(counts), math.comb(m + n, m)
    return mp.mpf(tail if k <= other else total - tail) / total


def r_mannwhitneyuc(m: mp.mpf, n: mp.mpf, u: mp.mpf) -> mp.mpf:
    return r_mannwhitneyu(m, n, m * n - math.ceil(u))


def _ansari_min_score[T: (int, np.ndarray)](k: T) -> T:
    """Sum the k smallest paired ranks."""
    return (k + 1) // 2 * (k // 2 + 1)


def ansari_support[T: (int, np.ndarray)](m: T, n: T) -> tuple[T, T]:
    return _ansari_min_score(m), _ansari_min_score(m + n) - _ansari_min_score(n)


def ansari_counts(m: int, n: int, w: int) -> tuple[int, int]:
    """Pack an exact subset-sum DP, one integer field per score."""
    total = math.comb(m + n, m)
    lo, hi = ansari_support(m, n)
    if w < lo or w >= hi:
        return (0 if w < lo else total), total

    scores = [1 + i // 2 for i in range(m + n)]
    reflect = w - lo > hi - w - 1
    if reflect:
        c = scores[-1] + 1
        lo, w = m * c - hi, m * c - w - 1
        scores = [c - r for r in reversed(scores)]

    # Use FLINT for the larger packed integers.
    one = flint.fmpz(1) if m + n > 200 else 1
    bits = total.bit_length()
    width = bits * (w - lo + 1)
    mask = (one << width) - 1
    rows = [one] + [one - 1] * m
    for i, r in enumerate(scores, 1):
        for j in range(min(i, m), 0, -1):
            shift = bits * (r - scores[j - 1])
            if shift < width:
                rows[j] = (rows[j] + (rows[j - 1] << shift)) & mask
    count = int(rows[m] % ((one << bits) - 1))
    return (total - count if reflect else count), total


def r_ansari(
    m: SupportsInt, n: SupportsInt, w: SupportsFloat, upper: bool = False
) -> mp.mpf:
    m, n, w = int(m), int(n), math.floor(w)
    if m > n:
        w = _ansari_min_score(m + n) - w - 1
        m, n, upper = n, m, not upper
    count, total = ansari_counts(m, n, w)
    return mp.mpf(total - count if upper else count) / total


def r_ansaric(m: mp.mpf, n: mp.mpf, w: mp.mpf) -> mp.mpf:
    return r_ansari(m, n, w, upper=True)


def ansari_args(r: Random, lo: int, hi: int, kind: str) -> tuple[int, int, float]:
    m, n = r.randint(lo, hi), r.randint(lo, hi)
    a, b = ansari_support(m, n)
    if kind == "tails":
        k = r.randint(0, (b - a) // 8)
        w = r.choice((a + k, b - k))
    elif kind == "center":
        s = m + n
        mu = m * _ansari_min_score(s) / s
        # The leading variance term suffices to set the sampling range.
        sigma = math.sqrt(m * n * s / 48)
        w = round(mu + r.uniform(-5, 5) * sigma)
    else:
        w = r.randint(a, b)
    return m, n, w + r.choice((0.0, 0.5))


section("Multivariate normal", 3)
add(
    "bivariate_normal_cdf",
    "h k r",
    r_bivariate_normal_cdf,
    D(U(-10, 10), U(-10, 10), U(-1, 1), n=2000),
    timeout=60,
)


def tvn_sampler(r: Random) -> tuple[float, ...]:
    """(h1, h2, h3, r12, r13, r23) with h in [-3, 3], and a positive definite correlation matrix:
    r12, r13 in [-0.9, 0.9], and r23 in r12 r13 +- 0.9 sqrt((1 - r12^2) (1 - r13^2))."""
    r12, r13 = r.uniform(-0.9, 0.9), r.uniform(-0.9, 0.9)
    r23 = r12 * r13 + r.uniform(-0.9, 0.9) * ((1 - r12 * r12) * (1 - r13 * r13)) ** 0.5
    return r.uniform(-3, 3), r.uniform(-3, 3), r.uniform(-3, 3), r12, r13, r23


add(
    "trivariate_normal_cdf",
    "h1 h2 h3 r12 r13 r23",
    r_trivariate_normal_cdf,
    D(
        sampler=tvn_sampler,
        label="h in [-3, 3], positive definite R",
        pretty=f"{nobreak('h\u2081, h\u2082, h\u2083', IN, U(-3, 3).pretty())}, "
        + f"{nobreak('r\u2081\u2082, r\u2081\u2083', IN, U(-0.9, 0.9).pretty())}, "
        + nobreak("r\u2082\u2083", IN, "r\u2081\u2082r\u2081\u2083")
        # on two lines, to keep the column narrow
        + "<br>"
        + nobreak(
            f"{PM} 0.9{SQRT}((1 {MINUS} r\u2081\u2082\u00b2)(1 {MINUS} r\u2081\u2083\u00b2))"
        ),
        n=1000,
    ),
    timeout=120,
    note="tvn abs",
)


def r_multivariate_normal_cdf(n: SupportsInt, h: mp.mpf, rho: mp.mpf) -> mp.mpf:
    with wdps(10):
        loading, scale = require_mpf(mp.sqrt(rho)), require_mpf(mp.sqrt(1 - rho))
        return mp.quad(
            lambda x: mp.npdf(x) * mp.ncdf((h - loading * x) / scale) ** int(n),
            [-mp.inf, 0, mp.inf],
        )


EQUICORRELATED_BOX: Final = D(Int(4, 20), U(-1, 1), U(0.1, 0.95), n=64)

add(
    "multivariate_normal_cdf",
    "n h rho",
    r_multivariate_normal_cdf,
    EQUICORRELATED_BOX,
    cpp=False,
    note="mvn",
)

section("Multivariate t", 3)


def _t_interval(
    lo: mp.mpf, hi: mp.mpf, nu: mp.mpf, k: mp.mpf | None = None, r: mp.mpf | int = 0
) -> mp.mpf | int:
    if hi <= lo:
        return 0
    # In x = sqrt(nu)*sinh(u), factor the span out of the quadrature.
    root = require_mpf(mp.sqrt(nu))
    a, b = (mp.asinh(x / root) for x in (lo, hi))
    span = b - a
    bounds: list[mp.mpf | int] = [0, 1]
    if k is not None and r and lo < k / r < hi:
        bounds.insert(1, (mp.asinh(k / (r * root)) - a) / span)
    scale = require_mpf(mp.sqrt((nu + 1) / (1 - r * r)))

    def integrand(t: mp.mpf) -> mp.mpf:
        u = a + span * t
        p = (
            1
            if k is None
            else r_stdtr(nu + 1, scale * (k / (root * mp.cosh(u)) - r * mp.tanh(u)))
        )
        return require_mpf(p * mp.sech(u) ** nu)

    return span * mp.quad(integrand, bounds) / mp.beta(nu / 2, 0.5)


def r_bivariate_t_cdf(h: mp.mpf, k: mp.mpf, r: mp.mpf, nu: mp.mpf) -> mp.mpf | int:
    if r == 1:
        return r_stdtr(nu, min(h, k))
    if r == -1:
        return _t_interval(-k, h, nu)

    # Condition on X = -sqrt(nu) cot(t). The power substitution removes
    # the endpoint pole for nu < 1. Split where the conditional CDF crosses 1/2.
    root = require_mpf(mp.sqrt(nu))
    end = mp.atan2(root, -h)
    power = max(1, 1 / nu)
    scale = require_mpf(mp.sqrt((nu + 1) / (1 - r**2)))

    def integrand(u: mp.mpf) -> mp.mpf:
        t = require_mpf(end * u**power)
        y = scale * (k * mp.sin(t) / root + r * mp.cos(t))
        return require_mpf(
            mp.sinc(t) ** (nu - 1) * u ** (power * nu - 1) * r_stdtr(nu + 1, y)
        )

    pts: list[mp.mpf | int] = [0, 1]
    if r and k / r < h:
        pts.insert(1, require_mpf((mp.atan2(root, -k / r) / end) ** (1 / power)))
    return require_mpf(
        power * end**nu * mp.quad(integrand, pts) / mp.beta(nu / 2, mp.mpf("0.5"))
    )


def r_trivariate_t_cdf(
    h: mp.mpf, k: mp.mpf, l: mp.mpf, a: mp.mpf, b: mp.mpf, c: mp.mpf, nu: mp.mpf
) -> mp.mpf | int:
    # Integrate Plackett's identity on the straight segment from (-1, b, -b)
    # to (a, b, c). At the initial matrix Y = -X.
    def evaluate() -> mp.mpf | int:
        for x, y, z, r, s in ((h, k, l, a, b), (h, l, k, b, a), (k, l, h, c, a)):
            if r == 1:
                return r_bivariate_t_cdf(min(x, y), z, s, nu)
            # A rank-one matrix also has a +1 pair.
            if r == -1 and abs(s) < 1:
                return _t_interval(-y, x, nu, z, s)

        base = _t_interval(-k, h, nu, l, b)

        def integrand(u: mp.mpf) -> mp.mpf:
            t = u * u
            p, q = -1 + (1 + a) * t, -b + (c + b) * t
            s = (1 + a) * t * (2 - (1 + a) * t)
            det = s * (1 - b * b) - ((c - a * b) * t) ** 2

            def term(
                h1: mp.mpf,
                h2: mp.mpf,
                h3: mp.mpf,
                r: mp.mpf,
                r1: mp.mpf,
                r2: mp.mpf,
                rr: mp.mpf,
            ) -> mp.mpf:
                d = 1 + (h2**2 + (h1 - r * h2) ** 2 / rr) / nu
                z = (h3 * rr - h1 * (r1 - r * r2) - h2 * (r2 - r * r1)) / require_mpf(
                    mp.sqrt(rr * det * d)
                )
                return require_mpf(r_stdtr(nu, z) / (mp.sqrt(rr) * d ** (nu / 2)))

            return u * (
                (1 + a) * term(h, k, l, p, b, q, s)
                + (c + b) * term(k, l, h, q, p, b, 1 - q * q)
            )

        return base + mp.quad(integrand, [0, 1]) / mp.pi

    for extra in (10, 70, 180):
        with wdps(extra):
            p = evaluate()
            if p > mp.power(10, 25 - mp.mp.dps):
                return p
    return p


def trivariate_t_domain(df: Dist) -> Domain:
    def sample(rng: Random) -> tuple[float, ...]:
        h = tuple(rng.uniform(-5, 5) for _ in range(3))
        a, b, p = (rng.uniform(-1, 1) for _ in range(3))
        c = a * b + p * math.sqrt((1 - a * a) * (1 - b * b))
        return *h, a, b, c, df.sample(rng)

    return D(
        sampler=sample,
        label=f"h in [-5, 5], PSD R, nu in {df.desc()}",
        pretty=nobreak("h\u2081, h\u2082, h\u2083", IN, U(-5, 5).pretty())
        + "<br>PSD R<br>"
        + nobreak(GREEK["nu"], IN, df.pretty())
        + (" (log)" if isinstance(df, LU) else ""),
        n=128,
    )


t_degrees = (Int(1, 30), LU(0.25, 100))
add(
    "bivariate_t_cdf",
    "h k r nu",
    r_bivariate_t_cdf,
    *(D(U(-5, 5), U(-5, 5), U(-1, 1), df, n=256) for df in t_degrees),
    cpp=False,
    note="tqmc",
)
add(
    "trivariate_t_cdf",
    "h1 h2 h3 r12 r13 r23 nu",
    r_trivariate_t_cdf,
    *(trivariate_t_domain(df) for df in t_degrees),
    cpp=False,
    note="tqmc",
    timeout=120,
)


def r_multivariate_t_cdf(
    n: SupportsInt, h: SupportsFloat, rho: SupportsFloat, df: SupportsFloat
) -> mp.mpf:
    """Integrate over the common normal factor shifted by a chi variate."""
    with flint.ctx.workdps(DPS):
        arb = flint.arb
        h, rho, df = (arb(float(x)) for x in (h, rho, df))
        c = h / (df * rho).sqrt()
        a = 1 + c * c
        # The density of Y = Z + c R, Z standard normal and R chi(df),
        # follows from the defining integral for the Hermite function H_(-df).
        k = (2 / arb.pi()).sqrt() * df.gamma() / (df / 2).gamma() / a ** (df / 2)
        b = -c / (2 * a).sqrt()
        g = -(rho / (2 * (1 - rho))).sqrt()
        n = int(n)
        # On Im(y) = v the integrand's L1 norm is at most exp((1+2*n*g^2)*v^2/2).
        # Poisson summation with this step bounds aliasing by 3*exp(-8*pi^2).
        step = 1 / (2 * (1 + 2 * n * g * g).sqrt())
        # For |Z| <= 12, R <= sqrt(df)+12 the shifted normal tails are negligible.
        limit = math.ceil(float((12 + abs(c) * (df.sqrt() + 12)) / step))
        p = arb(0)
        for j in range(-limit, limit + 1):
            y = j * step
            p += (-y * y / 2).exp() * (b * y).hermite_h(-df) * ((g * y).erfc() / 2) ** n
        p *= step * k
        assert p.rad() < arb("1e-22")
        return mp.mpf(p.str(30, radius=False, more=True))


EQUICORRELATED_BOX_PRETTY: Final = EQUICORRELATED_BOX.pretty(("n", "h", "rho"))

add(
    "multivariate_t_cdf",
    "n h rho df",
    r_multivariate_t_cdf,
    *(
        D(
            *EQUICORRELATED_BOX.dists,
            Int(df, df),
            pretty=f"{EQUICORRELATED_BOX_PRETTY}<br>df = {df}",
            n=64,
        )
        for df in (1, 2, 3, 5, 10, 30)
    ),
    D(*EQUICORRELATED_BOX.dists, LU(1, 100), n=64),
    D(Int(1, 3), U(-1, 1), U(0.1, 0.95), LU(1, 100), n=64),
    cpp=False,
    note="mvt",
)


def r_multivariate_t_ar1(
    n: SupportsInt, h: SupportsFloat, rho: SupportsFloat, df: SupportsFloat
) -> float:
    """Propagate the conditional Gaussian density, then integrate over the chi radius."""
    import numpy as np
    from scipy.integrate import quad
    from scipy.special import ndtr, roots_legendre

    n, h, rho, df = int(n), float(h), float(rho), float(df)
    root_df, sd, sqrt_tau = math.sqrt(df), math.sqrt(1 - rho**2), math.sqrt(math.tau)
    log_norm = (1 - df / 2) * math.log(2) - math.lgamma(df / 2)

    def integrate(order: int) -> float:
        nodes, weights = roots_legendre(order)
        nodes += h

        def density(r: float) -> float:
            s = r / root_df
            x = s * nodes
            w = s * weights / sqrt_tau
            upper, shift = s * h, rho * x
            p = w * np.exp(-0.5 * x * x) * ndtr((upper - shift) / sd)
            if n > 3:
                delta = (x[:, None] - shift) / sd
                kernel = w[:, None] * np.exp(-0.5 * delta * delta) / sd
                for _ in range(n - 3):
                    p = kernel @ p
            return float(p @ ndtr((upper + shift) / sd)) * math.exp(
                log_norm + (df - 1) * math.log(r) - r**2 / 2
            )

        # A chi variate exceeds sqrt(df) + 12 with probability below exp(-12^2/2).
        return quad(density, 0, root_df + 12, epsabs=0, epsrel=2e-12)[0]

    coarse, fine = integrate(32), integrate(64)
    assert abs(coarse - fine) <= 2e-11 * fine
    return fine


AR1_BOX: Final = (Int(3, 10), U(-1, 1), U(-0.9, 0.9), LU(1, 100))

add(
    "multivariate_t_cdf#ar1",
    "n h rho df",
    r_multivariate_t_ar1,
    D(
        *AR1_BOX,
        pretty="AR(1)<br>" + D(*AR1_BOX).pretty(("n", "h", "rho", "df")),
        call="multivariate_t_cdf_ar1",
        n=64,
    ),
    cpp=False,
    note="mvt_ar1",
)


_SRANGE_LOG_TOL: Final = 60


def _unimodal_trapezoid(
    f: Callable[[int], flint.arb], step: flint.arb, start: int = 0
) -> flint.arb:
    """Sum the unimodal f(j) from its largest term near the start outwards, times the step."""
    mode, top = start, f(start)
    for d in (1, -1):
        while (y := f(mode + d)) > top:
            mode, top = mode + d, y
    total = top
    for d in (1, -1):
        j = mode + d
        while (y := f(j)) > total * flint.arb(-_SRANGE_LOG_TOL).exp():
            total += y
            j += d
    return total * step


@lru_cache(maxsize=1)
def _normal_range_density(
    k: mp.mpf, df: mp.mpf
) -> tuple[Callable[[int], flint.arb], flint.arb]:
    """The density of ln(r) at multiples of a step, for the range r of k normal samples.

    The density is cached, as all q of a quantile search use the same multiples.
    """
    arb = flint.arb
    k_ = arb(k)
    # On Im(x) = v the integrand's L1 norm is at most exp(k*v^2/2) times its integral, and on
    # Im(ln(r)) = v it is 1/cos(2v)^(a+(k-1)/2) times that. Both steps then bound the aliasing
    # by 2*exp(-_SRANGE_LOG_TOL) (Poisson summation).
    x_step = arb.pi() * (2 / (k_ * _SRANGE_LOG_TOL)).sqrt()
    power = arb(df) + k_ - 1
    c = 4 * _SRANGE_LOG_TOL / power
    step = arb.pi() * c.sqrt().atan() / (power * (1 + c).log() / 4 + _SRANGE_LOG_TOL)

    @cache
    def density(j: int) -> flint.arb:
        r = (j * step).exp()

        def integrand(i: int) -> flint.arb:
            x = i * x_step
            lo, hi = ((x + d) / arb(2).sqrt() for d in (-r / 2, r / 2))
            return (-x * x).exp() * ((hi.erf() - lo.erf()) / 2) ** (k_ - 2)

        scale = k_ * (k_ - 1) / (2 * arb.pi()) * (-r * r / 4).exp()
        return r * scale * _unimodal_trapezoid(integrand, x_step)

    return density, step


def _r_studentized_range(q: mp.mpf, k: mp.mpf, df: mp.mpf, *, upper: bool) -> mp.mpf:
    """Average the chi tail at r/q over the density of the range r of k normal samples."""
    with flint.ctx.workdps(100):
        density, step = _normal_range_density(k, df)
        a = flint.arb(df) / 2

        def term(j: int) -> flint.arb:
            z = a * (2 * j * step).exp() / flint.arb(q) ** 2
            # Arb's bounds on this 1F1 can be too wide for z near a.
            if upper and 2 * z < a:
                f = z.hypgeom_1f1(1, a + 1, regularized=True)
                tail = z**a * (-z).exp() * f  # DLMF 8.5.1
            else:
                tail = z.gamma_upper(a, 1)
                tail = 1 - tail if upper else tail
            # A wide ball would end the sum too early.
            assert tail.rel_accuracy_bits() > 100
            return density(j) * tail

        p = _unimodal_trapezoid(term, step, start=round(math.log(q) / float(step)))
        assert p.rel_accuracy_bits() > 70
        return mp.mpf(p.str(30, radius=False, more=True))


def r_studentized_range_cdf(q: mp.mpf, k: mp.mpf, df: mp.mpf) -> mp.mpf:
    return _r_studentized_range(q, k, df, upper=False)


def r_studentized_range_sf(q: mp.mpf, k: mp.mpf, df: mp.mpf) -> mp.mpf:
    return _r_studentized_range(q, k, df, upper=True)


def _r_studentized_range_quantile(
    p: mp.mpf, k: mp.mpf, df: mp.mpf, *, upper: bool
) -> mp.mpf:
    if p > 0.5:
        p, upper = 1 - p, not upper
    with mp.workdps(20):
        return _invert_pos(
            lambda q: require_mpf(mp.log(_r_studentized_range(q, k, df, upper=upper))),
            require_mpf(mp.log(p)),
            3,
            decreasing=upper,
        )


def r_studentized_range_icdf(p: mp.mpf, k: mp.mpf, df: mp.mpf) -> mp.mpf:
    return _r_studentized_range_quantile(p, k, df, upper=False)


def r_studentized_range_isf(p: mp.mpf, k: mp.mpf, df: mp.mpf) -> mp.mpf:
    return _r_studentized_range_quantile(p, k, df, upper=True)


section("Studentized range", 3)
for f, r in [
    ("studentized_range_cdf", r_studentized_range_cdf),
    ("studentized_range_sf", r_studentized_range_sf),
]:
    add(
        f,
        "q k df",
        r,
        D(U(1, 10), Int(2, 20), Int(2, 120), n=128),
        D(LU(0.1, 100), LU(2, 100), LU(0.5, 1000), n=64),
        cpp=False,
        note="srange",
    )
critical: Dist
for f, r, critical in [
    ("studentized_range_icdf", r_studentized_range_icdf, U(0.9, 0.999)),
    ("studentized_range_isf", r_studentized_range_isf, LU(0.001, 0.1)),
]:
    add(
        f,
        "p k df",
        r,
        D(critical, Int(2, 20), Int(2, 120), n=64),
        D(LU(1e-10, 1), LU(2, 100), LU(0.5, 1000), n=32),
        cpp=False,
        note="srange",
        timeout=120,
    )


@cache
def _gauss_legendre(n: int, prec: int) -> list[tuple[flint.arb, flint.arb]]:
    """The nodes and weights on [0, 1]."""
    with flint.ctx.workprec(prec):
        rule = [flint.arb.legendre_p_root(n, k, weight=True) for k in range(n)]
        return [((1 + x) / 2, w / 2) for x, w in rule]


def arb_airy_fredholm(s: flint.arb) -> list[flint.arb]:
    """det(I - A), det(I + A), and the resolvents A (I - A)^-1 and A (I + A)^-1 at (0, 0), where A
    has the kernel Ai(x + y + s) on (0, inf).

    By Gauss-Legendre quadrature (Bornemann, Math. Comp. 79, 2010), with enough nodes for 29
    digits, checked by adding more."""
    t = float(s)
    ai_exponent = 2 / 3 * max(t, 0) ** 1.5
    det_exponent = max(-t, 0) ** 3 / 24 + max(-t, 0) ** 1.5 / 4
    end = (1.5 * (100 * math.log(2) + det_exponent + ai_exponent)) ** (2 / 3) - t
    n = int(60 + 4 * max(-t, 0) + det_exponent / 5)
    with flint.ctx.workprec(int(200 + 3 * det_exponent + 4 * ai_exponent)):
        rule = [
            (end * x, (end * w).sqrt()) for x, w in _gauss_legendre(n, flint.ctx.prec)
        ]
        half = [
            [u * v * (x + y + s).airy_ai() for y, v in rule[: i + 1]]
            for i, (x, u) in enumerate(rule)
        ]
        a = flint.arb_mat(
            n, n, [half[max(i, j)][min(i, j)] for i in range(n) for j in range(n)]
        )
        edge = flint.arb_mat([[u * (x + s).airy_ai()] for x, u in rule])
        eye = flint.arb_mat(n, n, 1)
        resolvents = [
            s.airy_ai() + sign * (edge.transpose() * (eye - sign * a).solve(edge))[0, 0]
            for sign in (1, -1)
        ]
        return [(eye - a).det(), (eye + a).det(), *resolvents]


def _arb_tracy_widom(i: int, beta: flint.arb, x: flint.arb) -> flint.arb:
    """The CDF, SF or PDF for i = 0, 1, 2 (Ferrari and Spohn, J. Phys. A 38, 2005)."""
    scale = flint.arb(2).sqrt() if beta == 4 else flint.arb(1)
    # The logarithmic derivatives of the determinants f and g are p / 2 and -q / 2.
    f, g, p, q = arb_airy_fredholm(scale * x)
    if beta == 1:
        cdf, pdf = f, f * p / 2
    elif beta == 2:
        cdf, pdf = f * g, f * g * (p - q) / 2
    else:
        cdf, pdf = (f + g) / 2, (f * p - g * q) / 4
    return (cdf, 1 - cdf, scale * pdf)[i]


def _arb_levy_stable(i: int, x: flint.arb, a: flint.arb, b: flint.arb) -> flint.arb:
    """The PDF, CDF or SF for i = 0, 1, 2 and alpha != 1, by the trapezoidal rule in q for the
    integral of the characteristic function over a ray arg(t) = -w, with ln|t| = c + q - exp(-q)."""
    arb, acb = flint.arb, flint.acb
    if b < 0:
        return _arb_levy_stable((0, 2, 1)[i], -x, a, -b)
    pi = arb.pi()
    shift = b * (pi * a / 2).tan()
    log_tol = (flint.ctx.prec + 16) * arb(2).log()

    def exponent(log_t: flint.acb) -> flint.acb:
        t, power = log_t.exp(), (a * log_t).exp()
        return -power - acb(0, 1) * (x * t + shift * (t - power))

    def decay(w: float) -> tuple[float, int]:
        """The largest exponent on the ray, and where its integrand becomes negligible."""
        largest = -math.inf
        for p in range(-20, 700):
            re = exponent(acb(p, -w)).real
            if re < -log_tol:
                return largest, p
            largest = max(largest, float(re))
        return math.inf, 0

    w = min((0.6, 0.3, 0.05, -0.3, -0.6), key=lambda w: decay(w)[0])
    _, end = decay(w)
    step = arb(1.5) / log_tol
    c = -abs(x).max(1).log()
    start = -(log_tol / a.min(1) - c + 5).log()

    def trapezoid(offset: float) -> flint.arb:
        total = arb(0)
        for k in range(int(float((end + 1 - c - start) / step)) + 2):
            q = start + (k + offset) * step
            log_t = acb(c + q - (-q).exp(), -w)
            term = exponent(log_t).exp() * (1 + (-q).exp())
            total += (term * log_t.exp()).real if i == 0 else term.imag
        return total * step / pi

    y, z = trapezoid(0), trapezoid(0.5)
    y = (y + z) / 2 + arb(0, abs(y - z).upper())
    return y if i == 0 else 0.5 + (y - w / pi) * (1 if i == 2 else -1)


section("Lévy alpha-stable", 3)
for f in ("levy_stable_cdf", "levy_stable_sf", "levy_stable_pdf"):
    add(
        f,
        "x a b",
        lambda x, a, b, f=f: _arb(f, x, a, b),
        D(U(-10, 10), U(0.5, 2), U(-1, 1), n=300),
        D(LU(1e-3, 1e4, 0), LU(0.3, 2), U(-1, 1), n=200),
        D(U(-10, 10), U(0.99, 1.01), U(-1, 1), n=100),
        cpp=False,
        note="stable",
    )


def _arb_pearson4_logpdf(x: flint.arb, m: flint.arb, nu: flint.arb) -> flint.arb:
    log_gamma = 2 * flint.acb(m, nu / 2).lgamma().real - m.lgamma()
    norm = log_gamma - (m - flint.arb(0.5)).lgamma() - flint.arb.pi().log() / 2
    return norm - m * (1 + x * x).log() - nu * x.atan()


def _arb_pearson4_cdf(x: flint.arb, m: flint.arb, nu: flint.arb) -> flint.arb:
    """For x != 0, by the 2F1 of Heinrich (2004) for x < 0, and by reflection for x > 0."""
    if x > 0:
        return 1 - _arb_pearson4_cdf(-x, m, -nu)
    z = 2 / flint.acb(1, -x)
    f = (flint.acb(-x, 1) * z.hypgeom_2f1(1, flint.acb(m, nu / 2), 2 * m)).real
    return f * _arb_pearson4_logpdf(x, m, nu).exp() / (2 * m - 1)


def _arb_gig_tail(
    start: flint.arb,
    p: flint.arb,
    psi: flint.arb,
    chi: flint.arb,
    factor: Callable[[flint.acb], flint.acb] = lambda _: flint.acb(1),
) -> flint.arb:
    """The integral of exp(-h(u)) factor(u) for u > start, with h(u) = (psi e^u + chi e^-u) / 2 - p u
    and |factor| <= 1. h is convex, so that the rest of the integral is below exp(-h) / h'."""
    total, lo = flint.arb(0), start
    width = 1 / (1 + psi * start.exp() + chi * (-start).exp())
    eps = flint.arb(2) ** -flint.ctx.prec
    while True:
        hi = lo + width
        total += flint.acb.integral(
            lambda u, _: (
                ((-psi * u.exp() - chi * (-u).exp()) / 2 + p * u).exp() * factor(u)
            ),
            lo,
            hi,
            abs_tol=eps * total.abs_upper(),
        ).real
        left, right = psi * hi.exp() / 2, chi * (-hi).exp() / 2
        slope = left - right - p
        if slope > 0 and (rest := (p * hi - left - right).exp() / slope) < eps * total:
            return total + flint.arb(0, rest.abs_upper())
        lo, width = hi, 2 * width


def _arb_geninvgauss_sf(x: flint.arb, p: flint.arb, b: flint.arb) -> flint.arb:
    if b * (x - 1 / x) / 2 < p:
        return 1 - _arb_gig_tail(-x.log(), -p, b, b) / (2 * b.bessel_k(p))
    return _arb_gig_tail(x.log(), p, b, b) / (2 * b.bessel_k(p))


def _arb_genhyperbolic_sf(
    x: flint.arb, p: flint.arb, a: flint.arb, b: flint.arb
) -> flint.arb:
    """The mean of P(b v + sqrt(v) Z > x) for a generalized inverse Gaussian v"""

    def normal_sf(u: flint.acb) -> flint.acb:
        root = (u / 2).exp()
        return ((x / root - b * root) / flint.arb(2).sqrt()).erfc() / 2

    zero, one = flint.arb(0), flint.arb(1)
    psi = (a - b) * (a + b)
    total = _arb_gig_tail(zero, p, psi, one, normal_sf)
    total += _arb_gig_tail(zero, -p, one, psi, lambda u: normal_sf(-u))
    return total * psi.sqrt() ** p / (2 * psi.sqrt().bessel_k(p))


def _arb_pearson(i: int, x: flint.arb, skew: flint.arb, kurt: flint.arb) -> flint.arb:
    """The CDF, SF and log PDF (i = 0, 1, 2), by the parameters of the types I, IV and VI."""
    if skew < 0:
        return _arb_pearson((1, 0, 2)[i], -x, -skew, kurt)
    r = 6 * (kurt + 2 - skew**2) / (3 * skew**2 - 2 * kurt)
    slope = skew * (r + 2)
    disc = slope**2 + 16 * (r + 1)
    root = abs(disc).sqrt()
    if disc < 0:
        m, nu, scale = 1 - r / 2, -r * slope / root, root / 4
        y = (x - slope / 4) / scale
        if i == 2:
            return _arb_pearson4_logpdf(y, m, nu) - scale.log()
        return _arb_pearson4_cdf(-y if i else y, m, -nu if i else nu)
    a = r / 2 * (1 - abs(slope) / root)
    if r > 0:
        b = r - a
        scale = (a * b / (r + 1)).sqrt() / r
        y = a / r + scale * x
        z, dz = y, scale / (y * (1 - y))
    else:
        b = 1 - r
        scale = (a * (a - r) / (-r - 1)).sqrt() / -r
        y = scale * x - a / r
        z, dz = y / (1 + y), scale / y
    if y <= 0 or z >= 1:
        return flint.arb((int(y > 0), int(y <= 0), "-inf")[i])
    if i == 2:
        log_beta = a.lgamma() + b.lgamma() - (a + b).lgamma()
        return a * z.log() + b * (1 - z).log() - log_beta + dz.log()
    return (1 - z).beta_lower(b, a, 1) if i else z.beta_lower(a, b, 1)


def r_pearson(f: str, *args: mp.mpf) -> mp.mpf:
    if f == "pearson_logpdf" and _arb("pearson_pdf", *args) == 0:
        return -mp.inf
    return _arb(f, *args)


def _pearson_domain(
    skew: LU, offset: LU, kurt: Callable[[float, float], float], name: str, *, n: int
) -> D:
    """The kurtosis is `kurt(skewness, u)`, where u from `offset` is `name`."""

    def sample(rng: Random) -> tuple[float, ...]:
        g = skew.sample(rng)
        return U(-5, 10).sample(rng), g, kurt(g, offset.sample(rng))

    return D(
        sampler=sample,
        label=f"x in [-5, 10], γ₁ in {skew.desc()}, {name} in {offset.desc()}",
        pretty="<br>".join(
            (
                nobreak("x", IN, "[−5, 10]"),
                nobreak("γ₁", IN, skew.pretty()) + " (log)",
                nobreak(name, IN, offset.pretty()) + " (log)",
            )
        ),
        n=n,
    )


section("Pearson", 3)
for f in ("pearson_cdf", "pearson_sf", "pearson_pdf", "pearson_logpdf"):
    add(
        f,
        "x skewness kurtosis",
        lambda x, skew, kurt, f=f: r_pearson(f, x, skew, kurt),
        _pearson_domain(
            LU(0.01, 10, 0),
            LU(0.01, 100),
            lambda g, u: g**2 - 2 + u,
            "γ₂ − γ₁² + 2",
            n=1000,
        ),
        # Near type III
        _pearson_domain(
            LU(0.3, 5, 0),
            LU(1e-12, 0.1, 0),
            lambda g, u: 1.5 * g**2 * (1 + u),
            "γ₂ / (1.5 γ₁²) − 1",
            n=500,
        ),
        cpp=False,
        note="zeros_c" if "log" in f else "",
    )

section("Pearson type IV", 3)
for f in ("pearson4_cdf", "pearson4_sf", "pearson4_pdf", "pearson4_logpdf"):
    add(
        f,
        "x m nu",
        lambda x, m, nu, f=f: _arb(f, x, m, nu),
        D(LU(1e-2, 100, 0), LU(0.6, 100), LU(1e-2, 100, 0), n=1000),
        D(LU(1e-3, 0.1, 0), LU(100, 1000), LU(1, 100, 0), n=500),
        cpp=False,
        note="zeros_c" if "log" in f else "",
    )

section("Tracy-Widom", 3)
for f in ("tracy_widom_cdf", "tracy_widom_sf", "tracy_widom_pdf"):
    add(
        f,
        "beta x",
        lambda beta, x, f=f: _arb(f, beta, x),
        *(
            D(
                sampler=lambda r, x=x: (r.choice((1, 2, 4)), x.sample(r)),
                label=f"beta in {{1, 2, 4}}, x in {x.desc()}",
                pretty=f"{nobreak(GREEK['beta'], IN, '{1, 2, 4}')}, "
                + nobreak("x", IN, x.pretty()),
                n=n,
            )
            for x, n in ((U(-6, 6), 256), (U(-12, 40), 128))
        ),
        cpp=False,
        note="tw",
        timeout=120,
    )

section("Tukey-Lambda", 3)
add(
    "tukeylambdacdf",
    "x lambda",
    r_tukeylambdacdf,
    D(U(-5, 5), U(-2, 2), n=2000),
    D(
        sampler=lambda r: above_neg_reciprocal(r, U(0.3, 1.3), 100),
        label="lambda in [0.3, 1.3], x up to 100 ulps above -1/lambda",
        pretty=f"{nobreak(GREEK['lambda'], IN, '[0.3, 1.3]')}, "
        + nobreak("x", f"up to 100 ulps above {MINUS}1/{GREEK['lambda']}"),
        n=2000,
    ),
    timeout=60,
)

section("Von Mises", 3)
add(
    "von_mises_cdf",
    "k x",
    r_von_mises_cdf,
    D(U(0, 10), U(-math.pi, math.pi), n=2000),
    D(LU(1e-3, 1e5), U(-math.pi, math.pi), n=2000),
    timeout=60,
)

section("Raised cosine", 3)
add("cosine_cdf", "x", r_cosine_cdf, D(U(-math.pi, math.pi)))
add("cosine_invcdf", "p", r_cosine_invcdf, D(U(0, 1)), D(LU(1e-300, 0.5)))

section("Discrete distributions")

section("Binomial", 3)


def kn_sampler(r: Random, n_hi: int = 1000) -> tuple[int, int]:
    n = int(10 ** r.uniform(0, math.log10(n_hi)))
    return r.randint(0, n), n


def kn_below_n(r: Random) -> tuple[int, int]:
    """`kn_sampler`, with k < n."""
    k, n = kn_sampler(r)
    return min(k, n - 1), n


def bdtri_tail_args(r: Random) -> tuple[int, int, float]:
    n = int(TailInt().sample(r))
    return r.randrange(n), n, TailProbability().sample(r)


def k_near_np(r: Random) -> tuple[int, int, float]:
    """(k, n, p) with n in [1e3, 2e9] (log), p in [1e-6, 1] (log), and k in np +- 6 sigma."""
    n, p = int(10 ** r.uniform(3, math.log10(2e9))), 10 ** r.uniform(-6, 0)
    k = round(n * p + r.uniform(-6, 6) * (n * p * (1 - p)) ** 0.5)
    return min(max(k, 0), n), n, p


KN = f"{nobreak('n', IN, '{1, ' + ELLIPSIS + ', 1000}')} (log), {nobreak('k', IN, '{0, ' + ELLIPSIS + ', n}')}"
for f, r in [("bdtr", r_bdtr), ("bdtrc", r_bdtrc)]:
    add(
        f,
        "k n p",
        r,
        D(
            sampler=lambda r: (*kn_sampler(r), r.uniform(0, 1)),
            label="n in {1, ..., 1000} (log), k in {0, ..., n}, p in [0, 1]",
            pretty=f"{KN}, {nobreak('p', IN, U(0, 1).pretty())}",
            n=5000,
        ),
        D(
            sampler=k_near_np,
            label="n in [1e3, 2e9] (log), p in [1e-6, 1] (log), k in np +- 6 sigma",
            pretty=f"{nobreak('n', IN, LU(1e3, 2e9).pretty())}, "
            + f"{nobreak('p', IN, LU(1e-6, 1).pretty())} (log), "
            + nobreak("k", IN, f"np {PM} 6{SIGMA}"),
            n=2000,
        ),
        timeout=60,
        note="binom_dist",
    )
add(
    "bdtri",
    "k n y",
    r_bdtri,
    D(
        sampler=lambda r: (*kn_below_n(r), r.uniform(0, 1)),
        label="n in {1, ..., 1000} (log), k in {0, ..., n - 1}, y in [0, 1]",
        pretty=f"{nobreak('n', IN, '{1, ' + ELLIPSIS + ', 1000}')} (log), "
        + f"{nobreak('k', IN, '{0, ' + ELLIPSIS + f', n {MINUS} 1}}')}, "
        + nobreak("y", IN, U(0, 1).pretty()),
        n=2000,
    ),
    D(
        sampler=bdtri_tail_args,
        label=f"n in {TailInt().desc()}, k in {{0, ..., n - 1}}, y in {TailProbability().desc()}",
        pretty=f"{nobreak('n', IN, TailInt().pretty())}, "
        + f"{nobreak('k', IN, '{0, ' + ELLIPSIS + f', n {MINUS} 1}}')}, "
        + nobreak("y", IN, TailProbability().pretty()),
        n=2000,
    ),
    timeout=120,
    note="inv",
)

add(
    "bdtrik",
    "y n p",
    r_bdtrik,
    D(U(0, 1), LU(1, 1000), U(0, 1), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "bdtrin",
    "k y p",
    r_bdtrin,
    D(LU(1e-2, 1000), U(0, 1), U(0, 1), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)

section("Negative binomial", 3)
for f, r in [("nbdtr", r_nbdtr), ("nbdtrc", r_nbdtrc)]:
    add(
        f,
        "k n p",
        r,
        D(Int(0, 1000), Int(1, 1000), U(0, 1), n=5000),
        D(ILU(1, 2 * 10**9), ILU(1, 2 * 10**9), LU(1e-300, 1), n=2000),
        timeout=60,
    )
add(
    "nbdtri",
    "k n y",
    r_nbdtri,
    D(Int(0, 1000), Int(1, 1000), U(0, 1), n=2000),
    D(TailInt(0), TailInt(), TailProbability(), n=2000),
    timeout=120,
    note="inv",
)
add(
    "nbdtrik",
    "y n p",
    r_nbdtrik,
    D(U(0, 1), LU(1e-2, 1000), U(0, 1), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)
add(
    "nbdtrin",
    "k y p",
    r_nbdtrin,
    D(LU(1e-2, 1000), U(0, 1), U(0, 1), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)

section("Poisson", 3)
for f, r in [("pdtr", r_pdtr), ("pdtrc", r_pdtrc)]:
    domains = [
        D(Int(0, 100), U(0, 100), n=5000),
        D(
            sampler=lambda r: (
                max(0, round((m := 10 ** r.uniform(1, 9)) + r.uniform(-6, 6) * m**0.5)),
                m,
            ),
            label="m in [10, 1e9] (log), k in m +- 6 sqrt(m)",
            pretty=f"{nobreak('m', IN, LU(10, 1e9).pretty())} (log), {nobreak('k', IN, f'm {PM} 6{SQRT}m')}",
            n=2000,
        ),
    ]
    if f == "pdtrc":
        domains.append(D(Int(1, 1), LU(10**-161.5, 1e-154), n=2000))
    add(f, "k m", r, *domains, timeout=60)
add(
    "pdtri",
    "k y",
    r_pdtri,
    D(Int(0, 100), U(0, 1), n=2000),
    D(TailInt(0), TailProbability(), n=2000),
    timeout=120,
    note="inv",
)
add(
    "pdtrik",
    "p m",
    r_pdtrik,
    D(U(0, 1), LU(1e-2, 1e4), n=2000),
    cpp=False,
    timeout=120,
    note="inv",
)

section("Poisson binomial", 3)


def ps_domain(dist: Dist) -> Domain:
    """k in {0, ..., n}, and the probabilities p of n in {1, ..., 50} trials."""

    def sampler(r: Random) -> list[float]:
        n = r.randint(1, 50)
        return [r.randint(0, n), *(dist.sample(r) for _ in range(n))]

    return D(
        sampler=sampler,
        label=f"k in {{0, ..., n}}, p in {dist.desc()}^n, n in {{1, ..., 50}}",
        pretty=f"{nobreak('k', IN, f'{{0, {ELLIPSIS}, n}}')}, {array('p', dist)}, "
        + nobreak("n", IN, Int(1, 50).pretty()),
        n=2000,
    )


for f, r in [
    ("poisson_binom_cdf", r_poisson_binom_cdf),
    ("poisson_binom_pmf_all", r_poisson_binom_pmf),
    ("poisson_binom_cdf_all", r_poisson_binom_cdf),
]:
    add(
        f,
        "k p",
        r,
        ps_domain(U(0, 1)),
        ps_domain(LU(1e-10, 0.1)),
        ps_domain(Offset(1, LU(1e-10, 0.1), -1)),
        cpp=f.endswith("_all"),
        note="elem" if f.endswith("_all") else "",
    )

section("Noncentral hypergeometric", 3)


def fisher_mode(
    m: int, n: int, draws: int, odds: mp.mpf | float, a: int, b: int
) -> int:
    while a < b:
        k = (a + b) // 2
        if odds * (n - k) * (draws - k) > (k + 1) * (m - n - draws + k + 1):
            a = k + 1
        else:
            b = k
    return a


def r_fisher(
    x: mp.mpf | int,
    m: SupportsInt,
    n: SupportsInt,
    draws: SupportsInt,
    odds: mp.mpf,
    kind: str,
) -> mp.mpf:
    m, n, draws = map(int, (m, n, draws))
    offset = m - n - draws
    lo, hi = max(0, -offset), min(n, draws)
    if math.isnan(x):
        return mp.nan
    if kind == "pmf" and (not lo <= x <= hi or x != math.floor(x)):
        return mp.mpf(0)
    x = math.floor(x) if math.isfinite(x) else x
    a, b = {"pmf": (x, x), "cdf": (lo, min(x, hi)), "sf": (max(x + 1, lo), hi)}[kind]
    if m <= 10**5:
        num, den = float(odds).as_integer_ratio()
        # Clear the common denominator den**(hi-lo) after factoring out odds**lo.
        w = math.comb(n, lo) * math.comb(m - n, draws - lo) * den ** (hi - lo)
        total, part = w, w if a <= lo <= b else 0
        for k in range(lo, hi):
            w = (w * ((n - k) * (draws - k) * num)) // (
                (k + 1) * (offset + k + 1) * den
            )
            total += w
            if a <= k + 1 <= b:
                part += w
        q = Fraction(part, total)
        return mp.mpf(q.numerator) / q.denominator

    mode = fisher_mode(m, n, draws, odds, lo, hi)
    log_odds = require_mpf(mp.log(odds))

    def log_weight(k: mp.mpf | int) -> mp.mpf:
        return k * log_odds - mp.fsum(
            require_mpf(mp.loggamma(j + 1)) for j in (k, n - k, draws - k, offset + k)
        )

    anchor = log_weight(mode)

    def interval(a: mp.mpf | int, b: mp.mpf | int) -> mp.mpf:
        if a > b:
            return mp.mpf(0)
        assert isinstance(a, int) and isinstance(b, int)
        center = min(max(mode, a), b)
        s = mp.mpf(1)
        cutoff = mp.eps / (b - a + 1)
        for step, end in [(-1, a), (1, b)]:
            w = mp.mpf(1)
            for k in range(center, end, step):
                j = min(k, k + step)
                r = (odds * ((n - j) * (draws - j))) / ((j + 1) * (offset + j + 1))
                w = w * r if step > 0 else w / r
                if w < cutoff:
                    break
                s += w
        return s * mp.exp(log_weight(center) - anchor)

    return interval(a, b) / interval(lo, hi)


def urn_domain(
    pop: Dist,
    region: str,
    count: int,
    center: Callable[[int, int, int, float, int, int], int],
    *,
    wide: bool = False,
) -> Domain:
    """Sample a support point or displace it from the center of the chosen urn law."""
    odds = LU(1e-3, 1e3)

    def sample(rng: Random) -> tuple[float, ...]:
        m = int(pop.sample(rng))
        n = rng.randint(m // 4, 3 * m // 4) if wide else rng.randint(1, min(m, 1024))
        draws = rng.randint(1, m)
        lo, hi = max(0, draws - (m - n)), min(n, draws)
        w = odds.sample(rng)
        if region == "support":
            x = rng.randint(lo, hi)
        else:
            mode = center(m, n, draws, w, lo, hi)
            # Approximate the width using the curvature at the mode.
            sd = 1 / math.sqrt(
                sum(
                    1 / (k + 1)
                    for k in (mode, n - mode, draws - mode, m - n - draws + mode)
                )
            )
            z = (
                rng.uniform(-3, 3)
                if region == "bulk"
                else rng.choice((-1, 1)) * rng.uniform(5, 35)
            )
            x = min(max(round(mode + z * sd), lo), hi)
        return x, m, n, draws, w

    reds = "[⌊M/4⌋, ⌊3M/4⌋]" if wide else "[1, min(M, 1024)]"
    draws_label = ", N in [1, M]" if wide else ""
    draws_pretty = f", {nobreak('N', IN, '[1, M]')}" if wide else ""
    return D(
        sampler=sample,
        label=f"M in {pop.desc()}, n in {reds}{draws_label}, odds in {odds.desc()}, x in {region}",
        pretty=f"{nobreak('M', IN, pop.pretty())}"
        + (" (log)" if isinstance(pop, ILU) else "")
        + f", {nobreak('n', IN, reds)}{draws_pretty}, {nobreak('odds', IN, odds.pretty())} (log), x in {region}",
        n=count,
    )


def wallenius_center(m: int, n: int, draws: int, odds: float, lo: int, hi: int) -> int:
    """Round Fog's implicit mean to a support point."""
    while lo < hi:
        k = (lo + hi) // 2
        x = k + 0.5
        if math.log1p(-x / n) > odds * math.log1p(-(draws - x) / (m - n)):
            lo = k + 1
        else:
            hi = k
    return lo


def r_wallenius(
    x: mp.mpf | int,
    m: SupportsInt,
    n: SupportsInt,
    draws: SupportsInt,
    odds: mp.mpf,
    kind: str,
) -> mp.mpf | int:
    """Exact rational draws for small urns and a high-precision clock integral otherwise."""
    if math.isnan(x):
        return mp.nan
    m, n, draws = map(int, (m, n, draws))
    w = m - n
    lo, hi = max(0, draws - w), min(draws, n)
    if odds == 0:
        hi = lo
    elif math.isinf(odds):
        lo = hi
    mass = kind == "pmf"
    if mass:
        if not lo <= x <= hi or x != math.floor(x):
            return mp.mpf(0)
    elif x < lo:
        return int(kind == "sf")
    elif x >= hi:
        return int(kind == "cdf")
    if lo == hi:
        return 1
    x = math.floor(x)
    upper = kind == "sf"
    if m <= 100:
        weight = flint.fmpq(*float(odds).as_integer_ratio())
        row = [flint.fmpq(1)] + [flint.fmpq(0)] * draws
        for i in range(draws):
            # Sweep backward so both updates use the previous draw's mass.
            for j in range(min(i, n), max(0, i - w) - 1, -1):
                red = (n - j) * weight
                white = w - i + j
                unit = row[j] / (red + white)
                row[j] = white * unit
                row[j + 1] += red * unit
        a = lo if kind == "cdf" else x + upper
        b = hi + 1 if upper else x + 1
        q = sum(row[a:b], flint.fmpq(0))
        return mp.mpf(int(q.p)) / int(q.q)

    # In the exponential race, condition on the (N-x)-th white arrival.
    k = draws - x
    if mass:
        d = (n - x) * odds + w - k
        factor = d * wallenius_choose(n, x)
    else:
        factor = k
        # Horner evaluation of the finite binomial CDF uses only positive terms.
        degree = n - x - 1 if upper else x
        with flint.ctx.workdps(mp.mp.dps):
            coeff = accumulate(
                range(degree), lambda c, j: c * (n - j) // (j + 1), initial=1
            )
            poly = flint.arb_poly(list(coeff))

    def density(u: mp.mpf | float) -> mp.mpf:
        t = mp.exp(u)
        p = -mp.expm1(-odds * t)
        white = -mp.expm1(-t)
        if mass:
            return t * white**k * mp.exp(-d * t) * p**x
        q = mp.exp(-odds * t)
        if upper:
            p, q = q, p
        with flint.ctx.workdps(mp.mp.dps):
            red_cdf = mp.mpf(poly(flint.arb(p / q))) * q**n
        return t * white ** (k - 1) * mp.exp(-(w - k + 1) * t) * red_cdf

    # Ternary search brackets the maximum in log time.
    a = float(require_mpf(mp.log(1 / (m * max(1, odds))))) - 2
    b = float(require_mpf(mp.log((draws + 1) / min(1, odds)))) + 2
    for _ in range(48):
        l, r = (2 * a + b) / 3, (a + 2 * b) / 3
        if density(l) < density(r):
            a = l
        else:
            b = r
    center = (a + b) / 2
    # Scale the peak to unity and truncate at working precision.
    peak = density(center)
    ends = []
    for sign in (-1, 1):
        step = 1 / math.sqrt(draws)
        while density(center + sign * step) > peak * mp.eps:
            step *= 2
        ends.append(center + sign * step)
    area = peak * mp.quadgl(lambda u: density(u) / peak, [ends[0], center, ends[1]])
    return area * wallenius_choose(w, k) * factor


def wallenius_choose(n: int, k: int) -> mp.mpf | int:
    """Use exact integers for small coefficients."""
    if n <= 10**5 or min(k, n - k) <= 1024:
        return math.comb(n, k)
    return mp.binomial(n, k)


for family, ref, center in [
    ("fisher", r_fisher, fisher_mode),
    ("wallenius", r_wallenius, wallenius_center),
]:
    domains = (
        urn_domain(Int(1, 100), "support", 1000, center),
        urn_domain(ILU(10**3, 10**5), "bulk", 200, center),
        urn_domain(ILU(10**3, 10**5), "tails", 200, center),
        urn_domain(ILU(10**6, 10**9), "bulk", 200, center),
        urn_domain(ILU(10**6, 10**9), "bulk", 32, center, wide=True),
    )
    for kind in ("pmf", "cdf", "sf"):
        add(
            f"nchypergeom_{family}_{kind}",
            "x M n N odds",
            lambda x, m, n, draws, odds, kind=kind, ref=ref: ref(
                x, m, n, draws, odds, kind
            ),
            *(domains if kind == "pmf" else domains[:-1]),
            cpp=False,
        )

section("Null distributions")

section("Ansari-Bradley", 3)
for f, r in [("ansari", r_ansari), ("ansaric", r_ansaric)]:
    add(
        f,
        "m n w",
        r,
        *(
            D(
                sampler=lambda rng, lo=lo, hi=hi, kind=kind: ansari_args(
                    rng, lo, hi, kind
                ),
                label=f"m, n in [{lo}, {hi}], w {desc} (half-integers)",
                pretty=f"{nobreak('m, n', IN, Int(lo, hi).pretty())}, "
                + nobreak("w", desc)
                + " (step 0.5)",
                n=points,
            )
            for lo, hi, kind, desc, points in (
                (1, 54, "full", "across the support", 1000),
                (55, 85, "tails", "in the outer eighths of the support", 500),
                (144, 192, "center", "within 5 standard deviations of the mean", 40),
            )
        ),
        cpp=False,
        note="ansari",
    )

section("Mann-Whitney U", 3)
for f, r in [("mannwhitneyu", r_mannwhitneyu), ("mannwhitneyuc", r_mannwhitneyuc)]:
    add(
        f,
        "m n u",
        r,
        *(
            D(
                sampler=lambda rng, hi=hi: (
                    m := rng.randint(1, hi),
                    n := rng.randint(1, hi),
                    rng.randint(0, m * n),
                ),
                label=f"m, n in [1, {hi}], u in [0, mn] (integers)",
                pretty=f"{nobreak('m, n', IN, Int(1, hi).pretty())}, "
                + nobreak("u", IN, "[0, mn]")
                + " (integers)",
                n=1000,
            )
            for hi in (16, 200)
        ),
        cpp=False,
        note="mwu_int",
    )


def _kendalltau_fraction(n: int, k: int) -> Fraction:
    degree = n * (n - 1) // 2
    if k < 0:
        return Fraction(0)
    if k >= degree:
        return Fraction(1)

    other = degree - k - 1
    limit = min(k, other) + 1
    counts = [1] + [0] * (limit - 1)
    for i in range(2, n + 1):
        prefix = list(accumulate(counts))
        counts = prefix[:i] + [a - b for a, b in zip(prefix[i:], prefix)]
    tail, total = sum(counts), math.factorial(n)
    return Fraction(tail if k <= other else total - tail, total)


def _kendalltau_fourier(n: int, k: int) -> mp.mpf:
    # Invert the centered lattice characteristic function. Scale t by 16 / sigma.
    # Up to 2*pi/n, the sine product is bounded by exp(-sigma**2*t**2 / 2).
    # Farther out, each factor with j >= n/2 has modulus <= 2/(n*sin(pi/n)).
    # These bound the omitted integral by 1e-48 for the sampled n.
    assert 1000 <= n <= 100_000
    with flint.ctx.workdps(DPS):
        arb, acb = flint.arb, flint.acb
        pi = arb.pi()
        sigma = (arb(n * (n - 1) * (2 * n + 5)) / 72).sqrt()
        h = 8 / sigma
        a = (n * (n - 1) // 2 - 2 * k - 1) * h

        # log(sinc(x)) = -sum(zeta(2*j) * (x/pi)**(2*j) / j).
        # Here (n*h/pi)**2 < 1/4, bounding the log series remainder by
        # 2*n*(1/4)**65 / (1 - 1/4).
        sums = [n]
        coeffs = [arb(0)]
        r = (h / pi) ** 2
        for p in range(1, 129):
            total = (n + 1) ** (p + 1) - 1
            total -= sum(math.comb(p + 1, j) * v for j, v in enumerate(sums))
            sums.append(total // (p + 1))
            if p % 2 == 0:
                coeffs.append(
                    -arb(p).zeta() * (sums[-1] - n) * r ** (p // 2) / (p // 2)
                )
        poly = flint.acb_poly(coeffs)
        integral = acb.integral(
            lambda x, _: poly(x * x).exp() * (a * x).sinc() / (h * x).sinc(), 0, 1
        )
        p = arb(1) / 2 - a / pi * integral.real
        # Enclose both truncation errors as well as Arb's integration error.
        p += arb(0, "1e-33")
        assert p.rad() < arb("1e-32")
        return mp.mpf(p.str(40, radius=False, more=True))


def r_kendalltau(n: SupportsInt, d: mp.mpf | int) -> mp.mpf:
    n, k = int(n), math.floor(d)
    if n >= 1000:
        return _kendalltau_fourier(n, k)
    p = _kendalltau_fraction(n, k)
    return mp.mpf(p.numerator) / p.denominator


def r_kendalltauc(n: SupportsInt, d: mp.mpf) -> mp.mpf:
    return r_kendalltau(n, int(n) * (int(n) - 1) // 2 - math.ceil(d))


def _kendalltau_sample(
    rng: Random, lo: int, hi: int, mode: str, *, upper: bool = False
) -> tuple[int, int]:
    n = rng.randint(lo, hi) if mode == "support" else int(ILU(lo, hi).sample(rng))
    degree = n * (n - 1) // 2
    if mode == "support":
        return n, rng.randint(0, degree)
    if mode == "edge":
        k = rng.randint(0, n)
        return n, rng.choice((k, degree - k))
    sigma = math.sqrt(n * (n - 1) * (2 * n + 5) / 72)
    if mode == "tail":
        z = rng.uniform(2.5, 12)
        return n, round(degree / 2 + (z if upper else -z) * sigma)
    return n, round(degree / 2 + rng.uniform(-3, 3) * sigma)


section("Kendall's tau", 3)
for f, r in [("kendalltau", r_kendalltau), ("kendalltauc", r_kendalltauc)]:
    upper = f == "kendalltauc"
    direction = "above" if upper else "below"
    sign = "+" if upper else MINUS
    add(
        f,
        "n d",
        r,
        D(
            sampler=lambda rng: _kendalltau_sample(rng, 1, 34, "support"),
            label="n in [1, 34], d in [0, n(n-1)/2] (integers)",
            pretty=f"{nobreak('n', IN, Int(1, 34).pretty())}, "
            + nobreak("d", IN, "[0, n(n\u22121)/2]")
            + " (integers)",
            n=1000,
            note="kt_int",
        ),
        D(
            sampler=lambda rng: _kendalltau_sample(rng, 35, 999, "edge"),
            label="n in [35, 999] (log), d within n of either endpoint (integers)",
            pretty=f"{nobreak('n', IN, ILU(35, 999).pretty())} (log), "
            "d within n of either endpoint (integers)",
            n=500,
            note="kt_int",
        ),
        D(
            sampler=lambda rng, upper=upper: _kendalltau_sample(
                rng, 68, 180, "tail", upper=upper
            ),
            label=f"n in [68, 180] (log), d between 2.5 and 12 sigma {direction} mean (rounded)",
            pretty=f"{nobreak('n', IN, ILU(68, 180).pretty())} (log), "
            + nobreak("d", IN, f"{MU} {sign} [2.5, 12]{SIGMA}")
            + " (rounded)",
            n=500,
            note="kt_int",
        ),
        D(
            sampler=lambda rng: _kendalltau_sample(rng, 1000, 100_000, "central"),
            label="n in [1000, 100000] (log), d within 3 standard deviations of the mean (rounded)",
            pretty=f"{nobreak('n', IN, ILU(1000, 100_000).pretty())} (log), "
            + nobreak("d", IN, f"{MU} {PM} 3{SIGMA}")
            + " (rounded)",
            n=500,
            note="kt_arb",
        ),
        cpp=False,
    )


section("Kolmogorov", 3)
for f, r in [
    ("kolmogorov", r_kolmogorov),
    ("kolmogc", r_kolmogc),
    ("kolmogp", r_kolmogp),
]:
    add(f, "x", r, D(U(0, 3)), D(LU(1e-3, 30)))
add("kolmogi", "q", r_kolmogi, D(U(0, 1), n=2000), D(LU(1e-300, 1), n=2000), note="inv")
add(
    "kolmogci",
    "p",
    r_kolmogci,
    D(U(0, 1), n=2000),
    D(LU(1e-300, 1), n=2000),
    note="inv",
)

section("Kolmogorov-Smirnov", 3)
# About where smirnov switches from the upper sum to the expansion of ln(sf)
SMIRNOV_LN_SF_MIN_NX: Final = 53 * math.log(2) / 2.0888
# Keeps the precision of `_smirnov_upper`, about 2 n x bits, below 4000.
SMIRNOV_UPPER_MAX_NX: Final = 1500
# Splits the domains from SMIRNOV_LN_SF_MIN_NX on; smirnov leaves the expansion at x sqrt(n) = 0.59
SMIRNOV_SPLIT_X_SQRT_N: Final = 1 / 20


def _smirnov_large_n(
    nx_lo: Callable[[float], float],
    nx_hi: Callable[[float], float],
    nx_pretty: str,
    n_max: int = 2**31 - 1,
    n_pretty: str = f"2\u00b3\u00b9 {MINUS} 1",
    edges: tuple[tuple[float, ...], ...] = (),
) -> Domain:
    """n log-uniform in {10^6 + 1, ..., n_max}, and n x log-uniform in [nx_lo(n), nx_hi(n)]."""

    def sample(r: Random) -> tuple[float, float]:
        n = ILU(SMIRNOV_MAX_COMPUTE_N + 1, n_max).sample(r)
        return n, LU(nx_lo(n), nx_hi(n)).sample(r) / n

    ns = f"{{10\u2076 + 1, {ELLIPSIS}, {n_pretty}}}"
    return D(
        sampler=sample,
        label=f"n in {{{SMIRNOV_MAX_COMPUTE_N + 1}, ..., {n_max}}} (log), n x in {nx_pretty} (log)",
        pretty=f"{nobreak('n', IN, ns)} (log), {nobreak('x', IN, f'{nx_pretty}/n')} (log)",
        n=1000,
        edges=edges,
    )


SMIRNOV_LARGE_N: Final = [
    _smirnov_large_n(
        lambda _: 1,
        lambda _: SMIRNOV_LN_SF_MIN_NX,
        "[1, 17.6]",
        edges=((2**20, 2**-20),),
    ),
    _smirnov_large_n(
        lambda _: SMIRNOV_LN_SF_MIN_NX,
        lambda n: min(math.sqrt(n) * SMIRNOV_SPLIT_X_SQRT_N, SMIRNOV_UPPER_MAX_NX),
        f"[17.6, min({SQRT}n/20, 1500)]",
    ),
    _smirnov_large_n(
        lambda n: math.sqrt(n) * SMIRNOV_SPLIT_X_SQRT_N,
        lambda _: SMIRNOV_UPPER_MAX_NX,
        f"[{SQRT}n/20, 1500]",
        round((SMIRNOV_UPPER_MAX_NX / SMIRNOV_SPLIT_X_SQRT_N) ** 2),
        "9\u00b710\u2078",
    ),
]


for f, r in [
    ("smirnov", r_smirnov),
    ("smirnovc", r_smirnovc),
    ("smirnovp", r_smirnovp),
]:
    domains = [
        D(ILU(1, 1000), U(0, 1), n=5000),
        D(ILU(1, 1000), LU(1e-300, 1), n=2000),
    ]
    if f == "smirnov":
        domains.append(
            D(
                sampler=lambda r: (
                    n := Int(2000, 10000).sample(r),
                    r.uniform(0.3, 2) / math.sqrt(n),
                ),
                label="n in {2000, ..., 10000}, x in [0.3, 2]/sqrt(n)",
                pretty=f"{nobreak('n', IN, Int(2000, 10000).pretty())}, "
                + nobreak("x", IN, f"[0.3, 2]/{SQRT}n"),
                n=2000,
            )
        )
    add(f, "n x", r, *domains, *SMIRNOV_LARGE_N, timeout=60)
for f, r in [("smirnovi", r_smirnovi), ("smirnovci", r_smirnovci)]:
    add(
        f,
        "n q" if f == "smirnovi" else "n p",
        r,
        D(ILU(1, 1000), U(0, 1), n=1000),
        timeout=120,
        note="inv",
    )

section("Two-sided one-sample Kolmogorov-Smirnov", 3)
KOLMOGN_N: Final = ILU(1, 1024)
KOLMOGN_SCALED_X: Final = U(0.2, 2.2)


def kolmogn_scaled(r: Random) -> tuple[float, float]:
    n = KOLMOGN_N.sample(r)
    root = math.sqrt(n)
    return n, r.uniform(KOLMOGN_SCALED_X.lo, min(KOLMOGN_SCALED_X.hi, root)) / root


for f in ("kolmogn1", "kolmogn1c"):
    add(
        f,
        "n x",
        lambda n, x, f=f: _arb(f, n, x),
        D(ILU(1, 128), U(0, 1), n=1000),
        D(
            sampler=kolmogn_scaled,
            label=f"n in {KOLMOGN_N.desc()}, x sqrt(n) in {KOLMOGN_SCALED_X.desc()} (x <= 1)",
            pretty=f"{nobreak('n', IN, KOLMOGN_N.pretty())} (log), "
            + f"{nobreak(f'x{SQRT}n', IN, KOLMOGN_SCALED_X.pretty())} (x \u2264 1)",
            n=256,
        ),
        cpp=False,
        note="arb",
    )


def rounded_lattice_floor(x: float, lcm: int) -> int:
    return bisect_right(range(lcm + 1), x, key=lambda k: k / lcm) - 1


def r_kolmogn2(
    m: SupportsInt, n: SupportsInt, x: mp.mpf, *, sf: bool = False
) -> mp.mpf:
    m, n = sorted((int(m), int(n)), reverse=True)
    g = math.gcd(m, n)
    a, b = m // g, n // g
    k = rounded_lattice_floor(float(x), a * n)
    row = [0] * (n + 1)
    row[0] = 1
    for i in range(m + 1):
        lo = max(0, -((k - b * i) // a))
        hi = min(n, (k + b * i) // a)
        if lo > hi:
            row[n] = 0
            break
        left = 0
        for j in range(lo, hi + 1):
            left += row[j]
            row[j] = left
    inside = row[n]
    total = math.comb(m + n, n)
    return mp.mpf(total - inside if sf else inside) / total


def two_sample_kolmogorov_domain(m: Int, n: Int, points: int, zmax: float) -> Domain:
    def sample(rng: Random) -> tuple[float, float, float]:
        a, b = m.sample(rng), n.sample(rng)
        return a, b, rng.uniform(0.35, zmax) / math.sqrt(a * b / (a + b))

    return D(
        sampler=sample,
        label=(
            f"m in [{m.lo}, {m.hi}], n in [{n.lo}, {n.hi}], "
            f"x sqrt(mn/(m+n)) in [0.35, {zmax:g}]"
        ),
        pretty=nobreak("m", IN, m.pretty())
        + "<br>"
        + nobreak("n", IN, n.pretty())
        + "<br>"
        + nobreak(f"x{SQRT}[mn/(m+n)]", IN, f"[0.35, {zmax:g}]"),
        n=points,
    )


section("Two-sample Kolmogorov-Smirnov", 3)
for f, sf in [("kolmogn2", False), ("kolmogn2c", True)]:
    add(
        f,
        "m n x",
        lambda m, n, x, sf=sf: r_kolmogn2(m, n, x, sf=sf),
        D(Int(1, 64), Int(1, 64), U(0, 1), n=1000),
        two_sample_kolmogorov_domain(Int(450, 540), Int(541, 640), 256, 2.2),
        two_sample_kolmogorov_domain(Int(10320, 10500), Int(420, 10000), 24, 5.0),
        D(Int(500, 1000), Int(500, 1000), U(0.01, 0.1), n=256),
        cpp=False,
        note="ks2_int",
    )


section("Cram\u00e9r-von Mises", 3)
add("cdf_cvm_inf", "x", r_cdf_cvm_inf, D(U(0, 2)), D(LU(1e-3, 100)))
add(
    "cdf_cvm",
    "x n",
    r_cdf_cvm,
    D(U(0, 2), Int(1, 1000), n=2000),
    D(LU(1e-3, 100), Int(1, 1000), n=2000),
    note="cvm",
)


CVM_MODERATE = [(2, 200), (4, 200), (16, 19), (20, 20), (25, 26), (32, 32)]


def cvm_rank_domain(
    sizes: str, pairs: list[tuple[int, int]], lo: float, hi: float
) -> Domain:
    # The reference takes up to two minutes, so repeat a few inputs.
    seeds = cycle(range(16))

    def sample(rng: Random) -> tuple[int, int, int]:
        if not pairs:
            rng = Random(next(seeds))
        m, n = (
            rng.choice(pairs)
            if pairs
            else (rng.randint(10_000, 1_000_000), rng.randint(10_000, 1_000_000))
        )
        p = m * n
        return (
            m,
            n,
            math.floor(p * ((4 * p - 1) / 6 + (m + n) * LU(lo, hi).sample(rng))),
        )

    return D(
        sampler=sample,
        label=f"{sizes}, T in [{lo}, {hi}] (log)",
        pretty=f"{sizes}, T {IN} [{lo}, {hi}] (log)",
        n=128 if pairs else 16,
        # Four SciPy exact tables fit repeated runs in the timing budget.
        bench_n=4 if pairs == CVM_MODERATE else None,
        note="cvm_rank" if pairs else "cvm_large",
    )


for f, sf in [("cdf_cvm_2samp", False), ("sf_cvm_2samp", True)]:
    add(
        f,
        "m n u",
        lambda m, n, u, sf=sf: r_cvm_2samp(m, n, u, sf),
        D(
            sampler=lambda rng: (
                m := rng.randint(1, 8),
                n := rng.randint(1, 8),
                rng.randint(2 * (m * n) ** 2 // 3, (m * n) ** 2),
            ),
            label="m, n in [1, 8], full support",
            pretty=nobreak("m, n", IN, Int(1, 8).pretty()) + ", full support",
            n=512,
            note="cvm_rank",
        ),
        cvm_rank_domain("moderate sizes", CVM_MODERATE, 0.06, 0.4),
        cvm_rank_domain("moderate sizes", CVM_MODERATE, 0.015, 2.0),
        cvm_rank_domain(
            f"m {IN} {{3, 4, 6, 8, 12}}, n = 312",
            [(m, 312) for m in (3, 4, 6, 8, 12)],
            0.3,
            1.1,
        ),
        cvm_rank_domain(f"m = n {IN} {{64, 96}}", [(64, 64), (96, 96)], 0.015, 2.0),
        cvm_rank_domain(
            f"m {IN} {{15, 20, 24}}, n = 240 - m",
            [(m, 240 - m) for m in (15, 20, 24)],
            0.015,
            2.0,
        ),
        cvm_rank_domain("10,000 to 1,000,000 per sample", [], 0.015, 4.0),
        cpp=False,
        timeout=240,
    )


section("Wilcoxon signed-rank", 3)


def wilcoxon_domain(lo: int, hi: int, n: int = 10000) -> Domain:
    """n in {lo, ..., hi}, and k in {0, ..., n (n + 1) / 2}, the support."""
    return D(
        sampler=lambda r: (m := r.randint(lo, hi), r.randint(0, m * (m + 1) // 2)),
        label=f"n in {{{lo}, ..., {hi}}}, k in {{0, ..., n (n + 1) / 2}}",
        pretty=f"{nobreak('n', IN, Int(lo, hi).pretty())}, "
        + nobreak("k", IN, f"{{0, {ELLIPSIS}, n(n + 1)/2}}"),
        n=n,
    )


for f, r in [
    ("wilcoxon_pmf_all", r_wilcoxon_pmf),
    ("wilcoxon_cdf_all", r_wilcoxon_cdf),
    ("wilcoxon_pmf", r_wilcoxon_pmf),
    ("wilcoxon_cdf", r_wilcoxon_cdf),
    ("wilcoxon_sf", r_wilcoxon_sf),
]:
    add(
        f,
        "n k",
        r,
        wilcoxon_domain(0, 50),
        wilcoxon_domain(51, 300, 2000),
        note={"wilcoxon_sf": "sf"}.get(f, "elem" if f.endswith("_all") else ""),
    )

section("Statistical transformations")


section("Box-Cox transformation", 3)
add(
    "boxcox",
    "x lambda",
    r_boxcox,
    D(LU(1e-3, 1e3), U(-5, 5)),
    D(LU(1e-300, 1e300), LU(1e-300, 1e3, 0)),
    D(U(0, 0), LU(1e-300, 1e-20, 0)),
)
add(
    "boxcox1p",
    "x lambda",
    r_boxcox1p,
    D(U(-1, 10), U(-5, 5)),
    D(LU(1e-300, 1e300), LU(1e-300, 1e3, 0)),
    D(U(-1, -1), LU(1e-300, 1e-20, 0)),
)
boxcox_inner = D(
    sampler=lambda r: above_neg_reciprocal(r, LU(1, 1e6), 60),
    label="lambda in [1, 1e6] (log), y up to 60 ulps above -1/lambda",
    pretty=f"{nobreak(GREEK['lambda'], IN, LU(1, 1e6).pretty())} (log), "
    + nobreak("y", f"up to 60 ulps above {MINUS}1/{GREEK['lambda']}"),
)
for f, r in [("inv_boxcox", r_inv_boxcox), ("inv_boxcox1p", r_inv_boxcox1p)]:
    add(
        f,
        "y lambda",
        r,
        D(U(-1, 1), U(-1, 1)),
        D(LU(1e-300, 10, 0), LU(1e-300, 0.1, 0)),
        boxcox_inner,
    )

section("Sigmoidal functions", 3)
# Around the f32 normal/subnormal, overflow, and round-to-zero transitions of exp(x).
EXP_TAIL_F32 = (87.0, 88.0, as_f32(128 * math.log(2)), 89.0, 103.0, 104.0)
NEG_EXP_TAIL_F32: Final = tuple((-x,) for x in EXP_TAIL_F32)
add(
    "logit",
    "p",
    r_logit,
    D(U(0, 1)),
    D(LU(1e-300, 0.5)),
    note="zeros_c",
    f32_edges=((F32_TINY,), (0.5,)),
)
add(
    "expit",
    "x",
    r_expit,
    D(U(-10, 10)),
    D(LU(1e-300, 750, 0)),
    f32_edges=(*NEG_EXP_TAIL_F32, (16.0,), (17.0,), (18.0,)),
)
add(
    "log_expit",
    "x",
    r_log_expit,
    D(U(-20, 20)),
    D(LU(1e-300, 1e300, 0)),
    f32_edges=tuple((x,) for x in EXP_TAIL_F32),
)

section("Information Theory functions")
add("entr", "x", r_entr, D(U(0, 2)), D(LU(1e-300, 1e300)), note="zeros_c")
for f, r in [("rel_entr", r_rel_entr), ("kl_div", r_kl_div)]:
    add(
        f,
        "x y",
        r,
        D(LU(1e-3, 1e3), LU(1e-3, 1e3)),
        D(LU(1e-300, 1e300), LU(1e-300, 1e300)),
        note="zeros_c",
    )
add("huber", "delta r", r_huber, D(U(0, 5), U(-10, 10)))
add(
    "pseudo_huber",
    "delta r",
    r_pseudo_huber,
    D(U(0, 5), U(-10, 10)),
    D(LU(1e-300, 1e300), LU(1e-300, 1e300, 0)),
)

section("Gamma and related functions")


gamma_pole_n: Final = Int(1, 170)
gamma_pole_k: Final = ILU(1, 52)


def gamma_pole_re(rng: Random, *, real: bool = False) -> float:
    pole = -gamma_pole_n.sample(rng)
    k = gamma_pole_k.sample(rng)
    sign = rng.choice((-1, 1))
    x = pole + sign * 2.0**-k
    # Keep real inputs off the singularity when the offset rounds away.
    return math.nextafter(pole, sign * math.inf) if real and x == pole else x


gamma_pole_bounds = f"{nobreak('n', IN, gamma_pole_n.pretty())}, {nobreak('k', IN, gamma_pole_k.pretty())} (log)"
gamma_real_poles = D(
    sampler=lambda r: (gamma_pole_re(r, real=True),),
    label="x = -n +- 2^-k, n in {1, ..., 170}, k in {1, ..., 52} (log), off the pole",
    pretty=f"{nobreak('x = −n ± 2⁻ᵏ')}, {gamma_pole_bounds}",
    n=2000,
)
add(
    "gamma",
    "x",
    r_gamma,
    D(U(-30, 30)),
    D(U(-170, 171.6)),
    D(LU(1e-300, 171)),
    gamma_real_poles,
)
GAMMA_LOG_DOMAINS = (D(U(-30, 30)), D(LU(1e-300, 1e300)), gamma_real_poles)
add("gammaln", "x", r_gammaln, *GAMMA_LOG_DOMAINS, note="zeros")
add("rgamma", "x", r_rgamma, D(U(-30, 30)), D(U(-200, 200)), gamma_real_poles)
add("digamma", "x", r_digamma, *GAMMA_LOG_DOMAINS, note="zeros")
add("digammainv", "y", r_digammainv, D(U(-10, 10)), D(U(-1000, 700)))
add("trigamma", "x", r_trigamma, *GAMMA_LOG_DOMAINS)
BETA_DOMAINS = (
    D(U(0, 20), U(0, 20)),
    D(LU(1e-300, 170), LU(1e-300, 170)),
    D(LU(1e-3, 1e6, 0), LU(1e-3, 1e6)),
)
add("beta", "a b", r_beta, *BETA_DOMAINS, note="neg")
add("betaln", "a b", r_betaln, *BETA_DOMAINS, note="zeros neg")
add(
    "pow_rising",
    "a m",
    r_poch,
    D(U(0, 10), U(-10, 10)),
    D(LU(1e-3, 100), LU(1e-3, 100, 0)),
    D(LU(1e-3, 1e6, 0), LU(1e-3, 100, 0)),
    note="neg",
)
add(
    "pow_rising_ln",
    "x d",
    r_pow_rising_ln,
    D(U(0, 5), U(-5, 5)),
    D(U(-20, 20), LU(1e-300, 0.25, 0), n=2000),
    D(LU(1e4, 1e300), LU(1e-300, 0.5, 0), n=2000),
    D(U(-100, 0), U(-100, 100)),
    D(
        sampler=lambda r: (
            x := r.uniform(-32, 32),
            -x - r.randint(0, 32) + LU(1e-15, 1e-3, 0).sample(r),
        ),
        label="x in [-32, 32], d = -x - j + delta, j in {0, ..., 32}, "
        "delta in +-[1e-15, 1e-3] (log)",
        pretty=f"{nobreak('x', IN, U(-32, 32).pretty())}, d = −x − j + δ, "
        + nobreak("j", IN, f"{{0, {ELLIPSIS}, 32}}")
        + ", "
        + nobreak("δ", IN, LU(1e-15, 1e-3, 0).pretty())
        + " (log)",
        n=2000,
    ),
    D(
        sampler=lambda r: (x := LU(1e4, 1e300).sample(r), x * r.uniform(-1, 1)),
        label="x in [1e4, 1e300] (log), d in [-x, x]",
        pretty=f"{nobreak('x', IN, LU(1e4, 1e300).pretty())} (log), "
        + nobreak("d", IN, "[−x, x]"),
        n=2000,
    ),
    cpp=False,
)
add("loggamma", "x", r_loggamma, D(U(0, 30)), D(LU(1e-300, 1e300)), note="zeros_c")
add("gammasgn", "x", r_gammasgn, D(U(-200, 200)))
add("lgam1p", "x", r_lgam1p, D(U(-0.9, 3)), D(LU(1e-300, 0.5, 0)))
add(
    "polygamma",
    "n x",
    r_polygamma,
    D(Int(1, 10), U(-10, 10)),
    D(Int(1, 50), LU(1e-3, 1e5)),
    D(Int(170, 220), U(5, 50), n=1000),
    cpp=False,
    note="zeros_c",
)
add(
    "multigammaln",
    "a d",
    r_multigammaln,
    D(
        sampler=lambda r: (
            (d := r.randint(1, 20)) / 2 - 0.5 + 10 ** r.uniform(-3, 3),
            d,
        ),
        label="d in {1, ..., 20}, a in (d - 1)/2 + [1e-3, 1e3] (log)",
        pretty=f"{nobreak('d', IN, Int(1, 20).pretty())}, "
        + nobreak("a", IN, f"(d {MINUS} 1)/2 + {LU(1e-3, 1e3).pretty()}")
        + " (log)",
    ),
    cpp=False,
    note="zeros_c",
)
add(
    "pow_falling",
    "x m",
    r_ff,
    D(U(0, 10), U(-10, 10)),
    D(LU(1e-3, 100), LU(1e-3, 100, 0)),
    cpp=False,
    note="neg",
)
add(
    "pow_falling_ln",
    "x m",
    r_pow_falling_ln,
    D(U(0, 10), U(-10, 10)),
    D(LU(1e-3, 100), LU(1e-3, 100, 0)),
    D(U(-100, 0), U(-100, 100)),
    D(LU(1e4, 1e300), LU(1e-300, 0.5, 0), n=2000),
    D(
        sampler=lambda r: (
            (x := r.uniform(-32, 32)),
            x + 1 + r.randint(0, 32) + LU(1e-15, 1e-3, 0).sample(r),
        ),
        label="x in [-32, 32], m = x + 1 + j + delta, j in {0, ..., 32}, "
        "delta in +-[1e-15, 1e-3] (log)",
        pretty=f"{nobreak('x', IN, U(-32, 32).pretty())}, m = x + 1 + j + \u03b4, "
        + nobreak("j", IN, f"{{0, {ELLIPSIS}, 32}}")
        + ", "
        + nobreak("\u03b4", IN, LU(1e-15, 1e-3, 0).pretty())
        + " (log)",
        n=2000,
    ),
    cpp=False,
)
for f, r in [
    ("gammainc", r_gammainc),
    ("gammaincc", r_gammaincc),
    ("log_gammainc", r_log_gammainc),
    ("log_gammaincc", r_log_gammaincc),
]:
    add(
        f,
        "a x",
        r,
        D(U(0, 20), U(0, 50)),
        D(LU(1e-300, 1e5), LU(1e-300, 1e5)),
        A_PM_SQRT_A,
        cpp=not f.startswith("log_"),
        timeout=60,
    )
add(
    "gammainc_da",
    "a x",
    r_gammainc_da,
    D(LU(1e-3, 1e3), LU(1e-6, 1e4)),
    D(U(0, 20), U(0, 50)),
    A_PM_SQRT_A,
    cpp=False,
    note="arb",
)
for f in ("betainc_da", "betainc_db"):
    add(
        f,
        "a b x",
        lambda a, b, x, f=f: _arb(f, a, b, x),
        D(U(0, 10), U(0, 10), U(0, 1)),
        D(LU(1e-3, 1e3), LU(1e-3, 1e3), U(0, 1)),
        ab_mu_pm_sigma(5),
        cpp=False,
        note="beta_dist arb",
        timeout=120,
    )
betainc_refs: list[tuple[str, Callable[[mp.mpf, mp.mpf, mp.mpf], mp.mpf], bool]] = [
    ("betainc", r_betainc, False),
    ("betaincc", r_betaincc, False),
    ("log_betainc", lambda a, b, x: _arb("log_betainc", a, b, x), True),
    ("log_betaincc", lambda a, b, x: _arb("log_betaincc", a, b, x), True),
]
for f, r, log in betainc_refs:
    # Bound the log cases to keep Arb's beta_lower tractable near the mean.
    domains = [ab_mu_pm_sigma(5 if log else 8)]
    if log:
        domains.append(D(LU(1e-3, 1e5), LU(1e-3, 1e5), U(0, 1)))
    add(
        f,
        "a b x",
        r,
        D(U(0, 10), U(0, 10), U(0, 1)),
        D(LU(1e-5, 1e3), LU(1e-5, 1e3), U(0, 1)),
        *domains,
        cpp=f == "betainc",
        note="beta_dist arb" if log else "beta_dist",
        timeout=120 if log else 60,
    )
for f, r in [("gammaincinv", r_gammaincinv), ("gammainccinv", r_gammainccinv)]:
    add(
        f,
        "a p" if f == "gammaincinv" else "a q",
        r,
        D(U(0, 20), U(0, 1), n=2000),
        D(LU(1e-3, 1e5), LU(1e-300, 1), n=2000),
        timeout=120,
        note="inv",
    )
for f, r in [("betaincinv", r_betaincinv), ("betainccinv", r_betainccinv)]:
    add(
        f,
        "a b y",
        r,
        D(U(0, 10), U(0, 10), U(0, 1), n=2000),
        D(LU(1e-3, 1e3), LU(1e-3, 1e3), LU(1e-300, 1), n=2000),
        cpp=f == "betaincinv",
        timeout=120,
        note="inv",
    )
gamma_pole_im = LU(1e-300, 1e-3, 0)
gamma_complex_poles = D(
    sampler=lambda r: (gamma_pole_re(r), gamma_pole_im.sample(r)),
    label=f"z = -n +- 2^-k + i eps, n in {{1, ..., 170}}, k in {{1, ..., 52}} (log), eps in {gamma_pole_im.desc()}",
    pretty=f"{nobreak('z = −n ± 2⁻ᵏ + iε')}, {gamma_pole_bounds}, "
    + nobreak("ε", IN, gamma_pole_im.pretty())
    + " (log)",
    n=2000,
)
gamma_off_axis = D(U(-100, 100), LU(20, 1e3, 0), n=2000)
for f, r in [
    ("gamma", mp.gamma),
    ("rgamma", mp.rgamma),
    ("loggamma", mp.loggamma),
    ("digamma", mp.digamma),
]:
    extra_gamma = [D(U(-200, 200), LU(10, 1e4, 0))] if f in ("gamma", "rgamma") else []
    if f == "rgamma":
        extra_gamma.append(D(Int(-170, 0), LU(1e-300, 1e-9, 0), n=2000))
    add(
        f"{f}#c",
        "re im",
        _c(r),
        CZ,
        gamma_complex_poles,
        gamma_off_axis,
        *extra_gamma,
        complex=True,
        note="zeros_c" if f in ("loggamma", "digamma") else "",
    )
add("trigamma#c", "re im", _c(lambda z: mp.psi(1, z)), CZ, complex=True)


def multibetaln_huge_sample(rng: Random) -> list[float]:
    n = rng.randint(2, 100)
    alpha = [LU(1e-3, 1).sample(rng) for _ in range(n - 1)]
    alpha.insert(rng.randrange(n), LU(1e16, 1e300).sample(rng))
    return alpha


add(
    "multibetaln",
    "alpha",
    r_multibetaln,
    D(
        sampler=lambda r: (LU(1e-3, 1e6).sample(r) for _ in range(3)),
        label="n = 3, alpha_i in [1e-3, 1e6] (log)",
        pretty=f"n = 3, {nobreak('\u03b1\u1d62', IN, LU(1e-3, 1e6).pretty())} (log)",
    ),
    D(
        sampler=lambda r: (LU(1e-3, 1e6).sample(r) for _ in range(r.randint(2, 100))),
        label="n in {2, ..., 100}, alpha_i in [1e-3, 1e6] (log)",
        pretty=f"{nobreak('n', IN, Int(2, 100).pretty())}, "
        f"{nobreak('\u03b1\u1d62', IN, LU(1e-3, 1e6).pretty())} (log)",
    ),
    D(
        sampler=multibetaln_huge_sample,
        label="n in {2, ..., 100}, one alpha_i in [1e16, 1e300], others in [1e-3, 1] (log)",
        pretty=f"{nobreak('n', IN, Int(2, 100).pretty())}, "
        f"{nobreak('one \u03b1\u1d62', IN, LU(1e16, 1e300).pretty())} (log), "
        f"{nobreak('other \u03b1\u1d62', IN, LU(1e-3, 1).pretty())} (log)",
        n=2000,
    ),
    cpp=False,
    note="arb_abs",
)
add(
    "ln_sub_digamma",
    "x",
    r_ln_sub_digamma,
    D(U(0, 20)),
    D(LU(1e-300, 1e300)),
    cpp=False,
    note="arb",
)
add(
    "barnes_g",
    "x",
    lambda x: _arb("barnes_g", x),
    D(U(-20, 20), n=2000),
    D(LU(1e-3, 100), n=2000),
    D(LU(1e-3, 100, -1), n=2000),
    cpp=False,
    note="arb",
)
add(
    "log_barnes_g",
    "x",
    lambda x: _arb("log_barnes_g", x),
    D(U(-20, 20), n=2000),
    D(LU(1e-3, 1e300), n=2000),
    D(LU(1e-3, 100, -1), n=2000),
    cpp=False,
    note="arb zeros_c",
)

section("Error function and Fresnel integrals")
add("erf", "x", r_erf, D(U(-6, 6)), D(LU(1e-300, 10, 0)))


def erfdiff_short(rng: Random) -> tuple[float, float]:
    h = LU(1e-300, 0.5).sample(rng)
    limit = min(5.0, math.ldexp(h, 50))
    a = rng.uniform(-limit, limit)
    return a, a + h


def erfdiff_tail(rng: Random) -> tuple[float, float]:
    a = U(5, 27).sample(rng)
    b = rng.uniform(a, 27)
    return (a, b) if rng.getrandbits(1) else (-b, -a)


def erfdiff_far_tail(rng: Random) -> tuple[float, float]:
    a = LU(27, 1e150).sample(rng)
    b = a * rng.uniform(1, 2)
    return (a, b) if rng.getrandbits(1) else (-b, -a)


ERFDIFF_DOMAINS = (
    D(U(-5, 5), U(-5, 5)),
    D(
        sampler=erfdiff_short,
        label="b = a + h, h in [1e-300, 0.5] (log), |a| <= min(5, 2^50 h)",
        pretty=f"b = a + h, h {IN} [{_u(1e-300)}, 0.5] (log), "
        f"|a| \u2264 min(5, 2{'50'.translate(SUP)} h)",
    ),
    D(
        sampler=erfdiff_tail,
        label="same sign, |a| and |b| in [5, 27]",
        pretty=f"same sign, |a| and |b| {IN} [5, 27]",
    ),
    D(U(-5, 0), U(0, 5)),
)
add("erfdiff", "a b", r_erfdiff, *ERFDIFF_DOMAINS, cpp=False)
add(
    "erfdiff_ln",
    "a b",
    r_erfdiff_ln,
    *ERFDIFF_DOMAINS,
    D(
        sampler=erfdiff_far_tail,
        label="same sign, x = min(|a|, |b|) in [27, 1e150] (log), max(|a|, |b|) <= 2x",
        pretty=f"same sign, x = min(|a|, |b|) {IN} [27, {_u(1e150)}] (log), "
        "max(|a|, |b|) \u2264 2x",
    ),
    cpp=False,
)

add("erfc", "x", r_erfc, D(U(-6, 27)), D(LU(1e-300, 27, 0)))
add("erfcx", "x", r_erfcx, D(U(-26, 26)), D(LU(1e-300, 1e300)))
add("erfinv", "y", r_erfinv, D(U(-1, 1)), D(Offset(1, LU(1e-16, 1), -1)))
add("erfcinv", "y", r_erfcinv, D(U(0, 2)), D(LU(1e-300, 1)))
add("erfi", "x", r_erfi, D(U(-6, 6)), D(LU(1e-300, 26.6, 0)))
add("dawsn", "x", r_dawsn, D(U(-10, 10)), D(LU(1e-300, 1e300, 0)))
VOIGT_SUBNORMAL_SIGMA = LU(1e-323, 1e-308)
add(
    "voigt_profile",
    "x sigma gamma",
    r_voigt_profile,
    D(U(-10, 10), U(0, 5), U(0, 5)),
    D(LU(1e-3, 1e3, 0), LU(1e-3, 1e3), LU(1e-3, 1e3)),
    D(
        sampler=lambda r: (
            (gamma := LU(0.1, 100).sample(r)) * r.uniform(0.1, 2) * r.choice((-1, 1)),
            VOIGT_SUBNORMAL_SIGMA.sample(r),
            gamma,
        ),
        label="sigma in [1e-323, 1e-308] (log), gamma in [0.1, 100] (log), |x|/gamma in [0.1, 2]",
        pretty=f"{nobreak(GREEK['sigma'], IN, VOIGT_SUBNORMAL_SIGMA.pretty())} (log), "
        + f"{nobreak(GREEK['gamma'], IN, '[0.1, 100]')} (log), "
        + nobreak(f"|x|/{GREEK['gamma']}", IN, "[0.1, 2]"),
    ),
    D(
        sampler=lambda r: (
            (sigma := VOIGT_SUBNORMAL_SIGMA.sample(r)) * r.uniform(5, 16),
            sigma,
            0,
        ),
        label="gamma = 0, sigma in [1e-323, 1e-308] (log), x/sigma in [5, 16]",
        pretty=f"{nobreak(GREEK['gamma'], '=', '0')}, "
        + f"{nobreak(GREEK['sigma'], IN, VOIGT_SUBNORMAL_SIGMA.pretty())} (log), "
        + nobreak(f"x/{GREEK['sigma']}", IN, "[5, 16]"),
    ),
)
for f, r in [
    ("erf", mp.erf),
    ("erfc", mp.erfc),
    ("wofz", c_wofz),
    ("erfcx", c_erfcx),
    ("erfi", mp.erfi),
    ("dawsn", c_dawsn),
]:
    extra_erf: tuple[Domain, ...] = ()
    if f == "erfc":
        extra_erf = (D(U(5, 15), U(26, 29), n=2000),)
    elif f == "dawsn":
        extra_erf = (D(U(0, 0), U(-20, 20), n=2000),)
    add(
        f"{f}#c",
        "re im",
        _c(r),
        D(U(-10, 10), U(-10, 10), n=5000),
        *ERF_STRIPS,
        *extra_erf,
        complex=True,
    )
add("fresnel.0", "x", r_fresnel_s, D(U(-10, 10)), D(LU(1e-300, 1e300, 0)))
add("fresnel.1", "x", r_fresnel_c, D(U(-10, 10)), D(LU(1e-300, 1e300, 0)))
for i in range(2):
    add(
        f"fresnel.{i}#c",
        "re im",
        lambda re, im, i=i: c_fresnel(re, im)[i],
        D(U(-10, 10), U(-10, 10), n=5000),
        D(
            sampler=lambda r: (
                re := LU(12, 1e3, 0).sample(r),
                r.choice((-1, 1)) * r.uniform(705, 713) / (math.pi * abs(re)),
            ),
            label="Re z in +-[12, 1000] (log), Im z in +-[705, 713]/(pi |Re z|)",
            pretty=f"{nobreak('Re z', IN, LU(12, 1e3, 0).pretty())} (log), "
            + nobreak("Im z", IN, f"{PM}[705, 713]/({_u(math.pi)} |Re z|)"),
            n=2000,
        ),
        complex=True,
    )
for i, f in enumerate(["plus.0", "plus.1", "minus.0", "minus.1"]):
    add(
        f"modified_fresnel_{f}",
        "x",
        lambda x, i=i: c_modified_fresnel(x)[i],
        D(U(0, 10)),
        D(LU(1e-300, 1e4)),
        complex=True,
    )

add("erf_zeros", "k", _erf_zero, each_k(), complex=True, note="zeros_n")
for i in range(2):
    add(
        f"fresnel_zeros.{i}",
        "k",
        lambda k, i=i: _fresnel_zero(i, k),
        each_k(),
        complex=True,
        note="zeros_k",
    )

section("Legendre functions")


def nm_sampler(r: Random, hi: int = 50) -> tuple[int, int]:
    n = r.randint(0, hi)
    return n, r.randint(-n, n)


def nm_nonneg(r: Random, hi: int) -> tuple[int, int]:
    """`nm_sampler` with m in {0, ..., n}."""
    n = r.randint(0, hi)
    return n, r.randint(0, n)


def legendre_note(f: str) -> str:
    """The notes of `f`; an `_all` row follows the row of its scalar function, with the same
    domains and reference."""
    return "zeros_c all" if f.endswith("_all") else "zeros_c"


ORDER_RANGE = f"{{{MINUS}n, {ELLIPSIS}, n}}"
ORDER_M: Final = nobreak("m", IN, ORDER_RANGE)
NM = f"{nobreak('n', IN, Int(0, 50).pretty())}, {ORDER_M}"
SPH_ANGLES = f"{nobreak(GREEK['theta'], IN, U(0, math.pi).pretty())}, " + nobreak(
    GREEK["phi"], IN, "[0, 2\u03c0]"
)
for f in ["legendre_p", "legendre_p_all"]:
    add(
        f,
        "n x",
        r_legendre,
        D(Int(0, 100), U(-1, 1)),
        D(Int(0, 30), LU(1, 1e3, 0)),
        note=legendre_note(f),
    )
for f, r in [
    ("assoc_legendre_p", r_assoc_legendre_p),
    ("assoc_legendre_p_all", r_assoc_legendre_p),
    ("assoc_legendre_p_norm", r_assoc_legendre_p_norm),
    ("assoc_legendre_p_norm_all", r_assoc_legendre_p_norm),
]:
    add(
        f,
        "n m x",
        r,
        D(
            sampler=lambda r: (*nm_sampler(r), r.uniform(-1, 1)),
            label="n in {0, ..., 50}, m in {-n, ..., n}, x in [-1, 1]",
            pretty=f"{NM}, {nobreak('x', IN, U(-1, 1).pretty())}",
        ),
        note=legendre_note(f),
    )
for f in ["sph_legendre_p", "sph_legendre_p_all"]:
    add(
        f,
        "n m theta",
        r_sph_legendre_p,
        D(
            sampler=lambda r: (*nm_sampler(r), r.uniform(0, math.pi)),
            label="n in {0, ..., 50}, m in {-n, ..., n}, theta in [0, pi]",
            pretty=f"{NM}, {nobreak(GREEK['theta'], IN, U(0, math.pi).pretty())}",
        ),
        *(
            (D(Int(100, 300), Int(0, 10), LU(1e-4, 1e-2), n=1000),)
            if f == "sph_legendre_p"
            else ()
        ),
        note=legendre_note(f),
    )
for f in ["sph_harm_y", "sph_harm_y_all"]:
    add(
        f,
        "n m theta phi",
        c_sph_harm_y,
        D(
            sampler=lambda r: (
                *nm_sampler(r),
                r.uniform(0, math.pi),
                r.uniform(0, 2 * math.pi),
            ),
            label="n in {0, ..., 50}, m in {-n, ..., n}, theta in [0, pi], phi in [0, 2 pi]",
            pretty=f"{NM}, {SPH_ANGLES}",
            n=5000,
        ),
        complex=True,
        note=legendre_note(f),
    )


def spin_sampler(r: Random, s: int | None = None) -> tuple[int, int, int, float, float]:
    n = r.randint(0 if s is None else abs(s), 50)
    if s is None:
        s = r.randint(-n, n)
    return s, n, r.randint(-n, n), r.uniform(0, math.pi), r.uniform(0, 2 * math.pi)


add(
    "spin_sph_harm_y",
    "s n m theta phi",
    c_spin_sph_harm_y,
    D(
        sampler=lambda r: spin_sampler(r, -2),
        label="s = -2, n in {2, ..., 50}, |m| <= n, theta in [0, pi], phi in [0, 2 pi]",
        pretty=f"{nobreak('s', '=', MINUS + '2')}, {nobreak('n', IN, Int(2, 50).pretty())}, "
        + f"{ORDER_M}, {SPH_ANGLES}",
        n=5000,
    ),
    D(
        sampler=spin_sampler,
        label="n in {0, ..., 50}, |s|, |m| <= n, theta in [0, pi], phi in [0, 2 pi]",
        pretty=f"{NM}, {nobreak('s', IN, ORDER_RANGE)}, {SPH_ANGLES}",
        n=5000,
    ),
    complex=True,
    cpp=False,
    note="zeros_c arb",
)
add(
    "pmv",
    "m v x",
    r_pmv,
    D(Int(0, 10), U(-50, 50), U(-1, 1), n=5000),
    D(Int(-12, -1), U(171, 10000), U(-1, 1), n=5000),
    D(Int(1, 12), U(171, 10000), U(-1, -0.9), n=1000),
    D(Int(-40, -1), U(-80, 80), U(-1, 1), n=2000),
    D(Int(-100, -50), U(90, 150), U(-0.99, 0.99), n=1000),
    note="zeros_c",
)
for i in range(2):
    add(
        f"legendre_q_all.{i}",
        "n x",
        lambda n, x, i=i: _ferrers_q(n, mp.mpf(0), x, bool(i)),
        D(Int(0, 100), U(-1, 1)),
        D(Int(0, 30), LU(1, 1e3, 0)),
        note="zeros_c all",
    )
for i in range(2):
    add(
        f"assoc_legendre_q_all.{i}",
        "n m x",
        lambda n, m, x, i=i: _ferrers_q(n, m, x, bool(i)),
        D(
            sampler=lambda r: (*nm_nonneg(r, 50), r.uniform(-1, 1)),
            label="n in {0, ..., 50}, m in {0, ..., n}, x in [-1, 1]",
            pretty=f"{nobreak('n', IN, Int(0, 50).pretty())}, "
            + f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')}, "
            + nobreak("x", IN, U(-1, 1).pretty()),
        ),
        D(
            sampler=lambda r: (*nm_nonneg(r, 30), LU(1, 1e3, 0).sample(r)),
            label="n in {0, ..., 30}, m in {0, ..., n}, x in +-[1, 1e3] (log)",
            pretty=f"{nobreak('n', IN, Int(0, 30).pretty())}, "
            + f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')}, "
            + f"{nobreak('x', IN, LU(1, 1e3, 0).pretty())} (log)",
        ),
        note="zeros_c all",
    )

# complex z: in the square [-1, 1] + [-1, 1] i, which avoids the branch cuts (-inf, -1] and
# [1, inf) of the Ferrers functions
ZC: Final = nobreak("Re\u00a0z,", "Im\u00a0z", IN, U(-1, 1).pretty())
for f in ["legendre_p", "legendre_p_all"]:
    add(
        f"{f}#c",
        "n re im",
        lambda n, re, im: c_legendre_p(n, 0, re, im),
        D(Int(0, 100), U(-1, 1), U(-1, 1), n=5000),
        D(Int(0, 30), LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0), n=5000),
        complex=True,
        note=legendre_note(f),
    )
for f, r in [
    ("assoc_legendre_p", c_legendre_p),
    ("assoc_legendre_p_all", c_legendre_p),
    ("assoc_legendre_p_norm", c_assoc_legendre_p_norm),
    ("assoc_legendre_p_norm_all", c_assoc_legendre_p_norm),
]:
    add(
        f"{f}#c",
        "n m re im",
        r,
        D(
            sampler=lambda r: (*nm_sampler(r), r.uniform(-1, 1), r.uniform(-1, 1)),
            label="n in {0, ..., 50}, m in {-n, ..., n}, re, im in [-1, 1]",
            pretty=f"{NM}, {ZC}",
            n=5000,
        ),
        complex=True,
        note=legendre_note(f),
    )
for f in ["sph_legendre_p", "sph_legendre_p_all"]:
    add(
        f"{f}#c",
        "n m re im",
        c_sph_legendre_p,
        D(
            sampler=lambda r: (*nm_sampler(r), r.uniform(0, math.pi), r.uniform(-2, 2)),
            label="n in {0, ..., 50}, m in {-n, ..., n}, re theta in [0, pi], im theta in [-2, 2]",
            pretty=f"{NM}, {nobreak('Re ' + GREEK['theta'], IN, U(0, math.pi).pretty())}, "
            + nobreak("Im " + GREEK["theta"], IN, U(-2, 2).pretty()),
            n=5000,
        ),
        complex=True,
        note=legendre_note(f),
    )


def near_unit_circle(r: Random) -> tuple[float, float]:
    """(Re z, Im z) with |z| in 1 +- [1e-12, 1e-2] (log), and arg z in [-pi, pi]."""
    a, t = Offset(1, LU(1e-12, 1e-2, 0)).sample(r), r.uniform(-math.pi, math.pi)
    return a * math.cos(t), a * math.sin(t)


# where `lqn` and `lqmn` switch from the Ferrers function to type 3 (and xsf, at |z| = 1.0001,
# from the forward to the backward recurrence)
UNIT_C = (
    nobreak("|z|", IN, f"1 {PM} {LU(1e-12, 1e-2).pretty()}")
    + f" (log), {nobreak('arg z', IN, U(-math.pi, math.pi).pretty())}"
)
UNIT_C_LABEL = "|z| in 1 +- [1e-12, 1e-2] (log), arg z in [-pi, pi]"
for i, r in enumerate([c_legendre_q, c_legendre_qp]):
    add(
        f"legendre_q_all.{i}#c",
        "n re im",
        lambda n, re, im, r=r: r(n, 0, re, im),
        D(Int(0, 100), U(-1, 1), U(-1, 1), n=5000),
        D(Int(0, 30), LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0), n=5000),
        D(
            sampler=lambda r: (Int(0, 30).sample(r), *near_unit_circle(r)),
            label=f"n in {{0, ..., 30}}, {UNIT_C_LABEL}",
            pretty=f"{nobreak('n', IN, Int(0, 30).pretty())}, {UNIT_C}",
            n=2000,
        ),
        D(Int(1, 20), LU(1e-15, 1e-12, 0), U(-5, 5), n=2000),
        D(Int(1, 20), U(-5, 5), LU(1e-15, 1e-12, 0), n=2000),
        complex=True,
        note="zeros_c all lq_unit",
    )
for i, r in enumerate([c_legendre_q, c_legendre_qp]):
    add(
        f"assoc_legendre_q_all.{i}#c",
        "n m re im",
        r,
        D(
            sampler=lambda r: (*nm_nonneg(r, 50), r.uniform(-1, 1), r.uniform(-1, 1)),
            label="n in {0, ..., 50}, m in {0, ..., n}, re, im in [-1, 1]",
            pretty=f"{nobreak('n', IN, Int(0, 50).pretty())}, "
            + f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')}, {ZC}",
            n=5000,
        ),
        D(
            sampler=lambda r: (
                *nm_nonneg(r, 30),
                LU(1e-3, 1e3, 0).sample(r),
                LU(1e-3, 1e3, 0).sample(r),
            ),
            label="n in {0, ..., 30}, m in {0, ..., n}, re, im in +-[1e-3, 1e3] (log)",
            pretty=f"{nobreak('n', IN, Int(0, 30).pretty())}, "
            + f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')}, "
            + nobreak("Re\u00a0z,", "Im\u00a0z", IN, LU(1e-3, 1e3, 0).pretty())
            + " (log)",
            n=5000,
        ),
        D(
            sampler=lambda r: (*nm_nonneg(r, 30), *near_unit_circle(r)),
            label=f"n in {{0, ..., 30}}, m in {{0, ..., n}}, {UNIT_C_LABEL}",
            pretty=f"{nobreak('n', IN, Int(0, 30).pretty())}, "
            + f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')}, {UNIT_C}",
            n=2000,
        ),
        complex=True,
        note="zeros_c all lq_unit",
    )

section("Orthogonal polynomials")


def poly(
    name: str,
    args: str,
    ref: RefFn,
    dists: list[Dist],
    int_n: int = 50,
    cpp: bool = True,
    extra: tuple[Domain, ...] = (),
) -> None:
    """A spec with an integer-degree domain (via the `_l` variant), and a real-degree one."""
    add(
        name,
        args,
        ref,
        D(Int(0, int_n), *dists, call=f"{name}_l"),
        D(U(0, int_n), *dists),
        *extra,
        cpp=cpp,
        note="zeros_c poly",
    )


EXTERIOR = LU(1.01, 4, 0)
RIGHT_EXTERIOR = U(1.01, 4)
JACOBI_NONCLASSICAL = U(-1.999, -1.001)
poly(
    "eval_jacobi",
    "n alpha beta x",
    r_jacobi,
    [U(-1, 10), U(-1, 10), U(-1, 1)],
    extra=(
        D(Int(1, 50), U(-0.9, 5), U(-0.9, 5), EXTERIOR, n=3000, call="eval_jacobi_l"),
        D(U(0.25, 50), U(-0.9, 5), U(-0.9, 5), RIGHT_EXTERIOR, n=3000),
        D(U(1, 50), JACOBI_NONCLASSICAL, U(-0.9, 5), U(-0.99, 1), n=3000),
        D(
            Int(1, 50),
            U(-0.9, 5),
            JACOBI_NONCLASSICAL,
            U(-1, 1),
            n=3000,
            call="eval_jacobi_l",
        ),
        D(Int(1, 50), U(-20, -1.1), U(-20, 5), U(-1, 1), n=3000, call="eval_jacobi_l"),
        D(U(0, 20), U(-5, 5), U(-5, 5), U(1, 1), n=2000),
    ),
)
poly(
    "eval_sh_jacobi",
    "n alpha beta x",
    r_sh_jacobi,
    [U(-1, 10), U(-1, 10), U(0, 1)],
    cpp=False,
)
ASSOC_JACOBI_N = Int(0, 50)
add(
    "eval_assoc_jacobi",
    "n alpha beta c x",
    r_assoc_jacobi,
    D(ASSOC_JACOBI_N, U(-1, 10), U(-1, 10), U(0, 10), U(-1, 1), n=3000),
    D(ASSOC_JACOBI_N, U(-1, 10), U(-1, 10), U(-1, 0), U(-1, 1), n=3000),
    D(ASSOC_JACOBI_N, U(-0.9, 5), U(-0.9, 5), U(0, 10), EXTERIOR, n=3000),
    cpp=False,
    note="zeros_c",
)
poly(
    "eval_gengegenbauer",
    "n p q x",
    r_gengegenbauer,
    [U(1, 10), U(0.5, 1), U(0, 1)],
    extra=(
        correlated(
            D(
                Int(5, 30),
                Int(-10, -1),
                LU(1e-12, 1e-6, 0),
                U(0.5, 3),
                U(-1, 1),
                n=500,
                call="eval_gengegenbauer_l",
            ),
            "n j d q x",
            lambda _r, n, j, d, q, x: (n, j + d, q, x),
            "p = j + d",
        ),
    ),
)
GEGENBAUER_NEG_ALPHA = U(-10, -0.5)
poly(
    "eval_gegenbauer",
    "n alpha x",
    r_gegenbauer,
    [U(-0.5, 10), U(-1, 1)],
    extra=(
        D(U(1, 50), U(-0.49, 5), RIGHT_EXTERIOR, n=3000),
        D(Int(1, 50), U(-0.49, 5), EXTERIOR, n=3000, call="eval_gegenbauer_l"),
        D(Int(1, 50), GEGENBAUER_NEG_ALPHA, U(-1, 1), n=3000, call="eval_gegenbauer_l"),
        D(Int(1, 50), GEGENBAUER_NEG_ALPHA, EXTERIOR, n=3000, call="eval_gegenbauer_l"),
        D(U(1, 50), GEGENBAUER_NEG_ALPHA, U(-1, 1), n=3000),
        D(U(1, 30), Offset(0.5, Int(-10, -1)), U(-1, 1), n=3000),
    ),
)
poly(
    "eval_chebyshev_t",
    "n x",
    r_chebyt,
    [U(-1, 1)],
    100,
    extra=(D(Int(-100, -1), EXTERIOR, n=3000, call="eval_chebyshev_t_l"),),
)
poly(
    "eval_chebyshev_u",
    "n x",
    r_chebyu,
    [U(-1, 1)],
    100,
    extra=(D(U(-100, -0.25), RIGHT_EXTERIOR, n=3000),),
)
poly("eval_chebyshev_c", "n x", r_chebyc, [U(-2, 2)], 100)
poly("eval_chebyshev_s", "n x", r_chebys, [U(-2, 2)], 100)
poly("eval_sh_chebyshev_t", "n x", r_sh_chebyt, [U(0, 1)], 100)
poly("eval_sh_chebyshev_u", "n x", r_sh_chebyu, [U(0, 1)], 100)
poly(
    "eval_legendre",
    "n x",
    r_legendre,
    [U(-1, 1)],
    100,
    extra=(
        D(Int(-100, -1), EXTERIOR, n=3000, call="eval_legendre_l"),
        D(U(-50, -0.25), RIGHT_EXTERIOR, n=3000),
    ),
)
poly("eval_sh_legendre", "n x", r_sh_legendre, [U(0, 1)], 100)
poly(
    "eval_genlaguerre",
    "n alpha x",
    r_genlaguerre,
    [U(-1, 10), U(0, 50)],
    extra=(
        D(ILU(1000, 10**5), U(-1, 10), U(0, 100), n=1000, call="eval_genlaguerre_l"),
    ),
)
poly(
    "eval_laguerre",
    "n x",
    r_laguerre,
    [U(0, 50)],
    extra=(D(U(-20, -0.25), U(-25, -0.01), n=3000),),
)


def cpoly(
    name: str,
    args: str,
    ref: RefFn,
    dists: list[Dist],
    int_n: int = 50,
    cpp: bool = True,
    extra: tuple[Domain, ...] = (),
) -> None:
    """`poly` for complex z, with an integer-valued and a real `f64` degree; `dists` ends with
    the distributions of Re z and Im z."""
    add(
        f"{name}#c",
        f"{args} re im",
        ref,
        D(Int(0, int_n), *dists, n=5000),
        D(U(0, int_n), *dists, n=5000),
        *extra,
        cpp=cpp,
        complex=True,
        note="zeros_c poly_c",
    )


# Shapes that give the 2F1 at w = (1 - x)/2 a large |c - a - b|, used with 1 < Re w < 3/2
LARGE_SHAPE = U(20, 250)


# Im z in +-1/2 the width of the real domain of Re z
cpoly(
    "eval_jacobi",
    "n alpha beta",
    c_jacobi,
    [U(-1, 10), U(-1, 10), U(-1, 1), U(-1, 1)],
    extra=(
        D(U(1, 50), JACOBI_NONCLASSICAL, U(-0.9, 5), U(-1, 1), U(-1, 1), n=5000),
        D(U(1, 50), LARGE_SHAPE, LARGE_SHAPE, U(-2, -1), U(-0.5, 0.5), n=1000),
    ),
)
cpoly(
    "eval_sh_jacobi",
    "n alpha beta",
    c_sh_jacobi,
    [U(-1, 10), U(-1, 10), U(0, 1), U(-0.5, 0.5)],
    cpp=False,
    extra=(D(U(1, 50), LARGE_SHAPE, LARGE_SHAPE, U(-0.5, 0), U(-0.25, 0.25), n=1000),),
)
cpoly(
    "eval_gengegenbauer",
    "n p q",
    c_gengegenbauer,
    [U(1, 10), U(0.5, 1), U(0, 1), U(-0.5, 0.5)],
    extra=(
        correlated(
            D(
                Int(5, 30),
                Int(-10, -1),
                LU(1e-12, 1e-6, 0),
                U(0.5, 3),
                U(-1, 1),
                U(-0.5, 0.5),
                n=500,
            ),
            "n j d q re im",
            lambda _r, n, j, d, q, re, im: (n, j + d, q, re, im),
            "p = j + d",
        ),
    ),
)
cpoly(
    "eval_gegenbauer",
    "n alpha",
    c_gegenbauer,
    [U(-0.5, 10), U(-1, 1), U(-1, 1)],
    extra=(
        D(Int(40, 100), U(-2, 5), U(-1, 1), U(-1, 1), n=2000),
        D(U(1, 50), LARGE_SHAPE, U(-2, -1), U(-0.5, 0.5), n=1000),
    ),
)
cpoly("eval_chebyshev_t", "n", c_chebyt, [U(-1, 1), U(-1, 1)], 100)
cpoly("eval_chebyshev_u", "n", c_chebyu, [U(-1, 1), U(-1, 1)], 100)
cpoly("eval_chebyshev_c", "n", c_chebyc, [U(-2, 2), U(-2, 2)], 100)
cpoly("eval_chebyshev_s", "n", c_chebys, [U(-2, 2), U(-2, 2)], 100)
cpoly("eval_sh_chebyshev_t", "n", c_sh_chebyt, [U(0, 1), U(-0.5, 0.5)], 100)
cpoly("eval_sh_chebyshev_u", "n", c_sh_chebyu, [U(0, 1), U(-0.5, 0.5)], 100)
cpoly("eval_legendre", "n", c_legendre, [U(-1, 1), U(-1, 1)], 100)
cpoly("eval_sh_legendre", "n", c_sh_legendre, [U(0, 1), U(-0.5, 0.5)], 100)
cpoly("eval_genlaguerre", "n alpha", c_genlaguerre, [U(-1, 10), U(0, 50), U(-25, 25)])
cpoly("eval_laguerre", "n", c_laguerre, [U(0, 50), U(-25, 25)])
for f, r, degree in [
    ("eval_hermite_h", r_hermite_h, Int(-20, -1)),
    ("eval_hermite_he", r_hermite_he, U(-20, -0.25)),
]:
    add(
        f,
        "n x",
        r,
        D(Int(0, 50), U(-10, 10), call=f"{f}_l"),
        D(U(0, 50), U(-10, 10), cpp=False),
        D(degree, U(-10, 10), n=3000, cpp=False),
        D(U(-20, -0.25), U(-20, -10), n=3000, cpp=False),
        note="zeros_c poly",
    )


def hahn_domain(name: str, pretty: str, x: Callable[[Random, int], float]) -> Domain:
    """N in {1, ..., 1000}, n in {0, ..., N}, alpha and beta in [-1, 100], and x(rng, N)."""

    def sample(r: Random) -> tuple[float, ...]:
        big_n = r.randint(1, 1000)
        a, b = r.uniform(-1, 100), r.uniform(-1, 100)
        return float(r.randint(0, big_n)), float(big_n), a, b, x(r, big_n)

    return D(
        sampler=sample,
        label=f"N in {{1, ..., 1000}}, n in {{0, ..., N}}, alpha, beta in [-1, 100], x {name}",
        pretty=f"{nobreak('N', IN, Int(1, 1000).pretty())}, "
        + f"{nobreak('n', IN, f'{{0, {ELLIPSIS}, N}}')}, "
        + f"{nobreak(GREEK['alpha'] + ',', GREEK['beta'], IN, U(-1, 100).pretty())}, "
        + nobreak("x", IN, pretty),
        n=2000,
        cpp=False,
    )


add(
    "eval_hahn",
    "n N alpha beta x",
    r_hahn_q,
    hahn_domain(
        "in {0, ..., N}", f"{{0, {ELLIPSIS}, N}}", lambda r, m: float(r.randint(0, m))
    ),
    hahn_domain("in [0, N]", "[0, N]", lambda r, m: r.uniform(0, m)),
    hahn_domain(
        "in [-N, 0] or [N, 2N]",
        f"[{MINUS}N, 0] \u222a [N, 2N]",
        lambda r, m: r.uniform(-m, 0) if r.random() < 0.5 else r.uniform(m, 2 * m),
    ),
    note="zeros_c",
)


class PointBatchDomain(Domain):
    """Project every lane for accuracy and sample one lane per call for timing."""

    # Around the four-point recurrence block, plus a longer batch.
    lengths: ClassVar[tuple[int, ...]] = (3, 4, 5, 128)
    params: Domain
    x: U
    extra: tuple[float, ...]

    def __init__(
        self,
        call: str,
        args: str,
        params: tuple[Dist, ...],
        x: U,
        extra: tuple[float, ...],
    ) -> None:
        self.params, self.x, self.extra = D(*params), x, extra
        argnames = args.split()
        lengths = f"{{{', '.join(map(str, self.lengths))}}}"
        extras = ", ".join(map(_u, extra))
        super().__init__(
            label=f"{self.params.desc(argnames)}, x in {x.desc()} or {{{extras}}}, "
            f"length in {lengths}, array or slice",
            pretty=f"{self.params.pretty(argnames)}, "
            + array("x", x, extras, length="\u1d38")
            + f", {nobreak('L', IN, lengths)} (array / slice)",
            # One ordinary and one mixed batch at each length for each overload.
            n=4 * sum(self.lengths),
            call=call,
        )

    def batch(self, rng: Random, length: int, mixed: bool) -> tuple[float, ...]:
        args = list(self.params.sample(rng))
        args.extend(self.x.sample(rng) for _ in range(length))
        if mixed:
            args[-len(self.extra) :] = self.extra
        return tuple(args)

    @override
    def sample(self, rng: Random) -> tuple[float, ...]:
        use_slice = float(rng.randrange(2))
        length = rng.choice(self.lengths)
        j = float(rng.randrange(length))
        return (use_slice, j, *self.batch(rng, length, rng.random() < 0.5))

    @override
    def samples(self, rng: Random, n: int) -> list[tuple[float, ...]]:
        def lanes() -> Iterable[tuple[float, ...]]:
            for length, mixed, use_slice in product(
                self.lengths, (False, True), (0.0, 1.0)
            ):
                batch = self.batch(rng, length, mixed)
                for j in range(length):
                    yield (use_slice, float(j), *batch)

        return list(islice(lanes(), n))


def batch_poly(
    name: str,
    args: str,
    ref: RefFn,
    params: tuple[Dist, ...],
    x: U,
    extra: tuple[float, ...],
) -> None:
    n_params = len(params)

    def lane(_use_slice: mp.mpf, j: mp.mpf, *args_x: mp.mpf) -> Ref:
        args = (*args_x[:n_params], args_x[n_params + int(j)])
        return ref(*args)

    add(
        f"{name}#batch",
        f"slice j {args} x",
        lane,
        PointBatchDomain(f"{name}_batch", args, params, x, extra),
        note="zeros_c",
        cpp=False,
    )


batch_poly(
    "eval_hahn",
    "n N alpha beta",
    r_hahn_q,
    (Int(3, 24), U(100, 100), U(-0.5, 2), U(-0.5, 2)),
    # Centered points and a short mixed batch with both endpoints and an exterior point.
    U(26, 72),
    (0, 101, 100),
)
batch_poly(
    "eval_jacobi",
    "n alpha beta",
    r_jacobi,
    (Int(3, 50), U(-0.5, 2), U(-0.5, 2)),
    U(-1, 1),
    (-1, 1, 1.25),
)
batch_poly("eval_legendre", "n", r_legendre, (Int(2, 100),), U(-1, 1), (-1, 0, 1.25))
batch_poly(
    "eval_hermite_he", "n", r_hermite_he, (Int(2, 50),), U(-10, 10), (-10, 0, 10)
)

NK100 = Int(1, 100)
GG = D(
    sampler=lambda r: (
        n := r.randint(1, 100),
        r.randint(1, n),
        (q := r.uniform(0.5, 10)) + r.uniform(-1, 10),
        q,
    ),
    label="n in {1, ..., 100}, k in {1, ..., n}, p - q in [-1, 10], q in [0.5, 10]",
    pretty=f"{nobreak('n', IN, NK100.pretty())}, "
    + f"{nobreak('k', IN, f'{{1, {ELLIPSIS}, n}}')}, "
    + f"{nobreak(f'p {MINUS} q', IN, U(-1, 10).pretty())}, "
    + nobreak("q", IN, U(0.5, 10).pretty()),
    n=1000,
)
AB = {"alpha": U(-1, 10), "beta": U(-1, 10)}
for f, args, dom in [
    ("jacobi", "alpha beta", nk_domain(NK100, AB)),
    ("sh_jacobi", "alpha beta", nk_domain(NK100, AB)),
    ("gengegenbauer", "p q", GG),
    ("legendre", "", nk_domain(ILU(1, 1000), {})),
    ("legendre_lobatto", "", nk_domain(ILU(2, 1000), {})),
    ("legendre_radau", "", nk_domain(ILU(1, 1000), {})),
    ("sh_legendre", "", nk_domain(ILU(1, 1000), {})),
    *(
        (f"{s}chebyshev_{t}", "", nk_domain(ILU(1, 1000), {}, 2000))
        for s in ["", "sh_"]
        for t in ["t", "u", "c", "s"]
        if not (s and t in "cs")
    ),
    ("gegenbauer", "alpha", nk_domain(NK100, {"alpha": U(-0.5, 10)})),
    ("genlaguerre", "alpha", nk_domain(NK100, {"alpha": U(-1, 10)})),
    ("laguerre", "", nk_domain(ILU(1, 1000), {})),
    ("hermite_h", "", nk_domain(ILU(1, 1000), {})),
    ("hermite_he", "", nk_domain(ILU(1, 1000), {})),
]:
    for i in range(2):
        add(
            f"roots_{f}.{i}",
            f"n k {args}".strip(),
            # pyrefly: ignore [bad-argument-type, implicit-any-lambda]  # pyrefly bug: keyword-only lambda defaults
            lambda *a, f=f, i=i: r_gauss(f, i, *a),
            dom,
            cpp=False,
            note="gauss",
        )


def zernike_domain(hi: int) -> Domain:
    def sample(rng: Random) -> tuple[int, int, float]:
        n = rng.randint(0, hi)
        m = n % 2 + 2 * rng.randint(0, n // 2)
        return n, m, rng.random()

    return D(
        sampler=sample,
        label=f"n in {{0, ..., {hi}}}, m in {{n % 2, n % 2 + 2, ..., n}}, rho in [0, 1]",
        pretty=f"{nobreak('n', IN, Int(0, hi).pretty())}, "
        f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')} (n {MINUS} m even), "
        f"{nobreak(GREEK['rho'], IN, U(0, 1).pretty())}",
    )


add(
    "eval_zernike_radial",
    "n m rho",
    r_zernike_radial,
    zernike_domain(100),
    zernike_domain(1000),
    cpp=False,
    note="arb zernike",
)

HYP_DELTA: Final = LU(1e-10, 1e-2, 0)


def hyp1f1_terminating(args: str, dist: U, n: int, *, adjacent: bool) -> Domain:
    names = ("N d " if adjacent else "N ") + args
    delta = (HYP_DELTA,) if adjacent else ()
    z_dists = (dist,) * len(args.split())

    def sample(r: Random, order: float, *tail: float) -> tuple[float, ...]:
        a = -r.randint(0, int(order))
        if adjacent:
            d, *z = tail
            return a, -order + d, *z
        return a, -order, *tail

    return correlated(
        D(Int(0, 50), *delta, *z_dists, n=n),
        names,
        sample,
        "a = -m",
        "b = -N + d" if adjacent else "b = -N",
        "0 <= m <= N (integers)",
    )


def _arb_lauricella_fd(*args: flint.arb) -> flint.arb:
    """Carlson's R_{-a}(b; z) (DLMF 19.16.11, 19.19.2) about the midpoint m of the z_i."""
    n = len(args) // 2 - 1
    a, *b, c = args[: n + 2]
    z = [flint.arb(1), *(1 - x for x in args[n + 2 :])]
    b = [c - sum(b, flint.arb(0)), *b]
    m = (min(z, key=float) + max(z, key=float)) / 2
    w = [1 - v / m for v in z]
    radius = reduce(flint.arb.max, map(abs, w))
    growth = sum((abs(u * v) for u, v in zip(b, w)), flint.arb(0))
    # term * k = sum(h), and |a + j| <= ratio |c + j| for all j >= k > kmin
    h, term, y, k = [flint.arb(0)] * (n + 1), flint.arb(1), flint.arb(1), 0
    kmin = max(0, -float(a), -float(c)) + 1
    while True:
        ratio = (a + k) / (c + k)
        q = abs(ratio).max(1) * (radius + growth / max(k, 1))
        if k > kmin and q < 1:
            rest = sum(map(abs, h), flint.arb(0)) * q / ((k + 1) * (1 - q))
            if rest <= abs(y).upper() * flint.arb(2) ** -flint.ctx.prec:
                return (y + flint.arb(0, rest.upper())) * m ** (-a)
        h = [v * (s + u * term) * ratio for s, u, v in zip(h, b, w)]
        k += 1
        term = sum(h, flint.arb(0)) / k
        y += term


def r_lauricella_fd(*args: mp.mpf) -> mp.mpf:
    *params, x1, x2, x3 = args
    if params == [1.5, 0.5, 0.5, 1, 2.5]:
        # https://dlmf.nist.gov/19.16.E16
        return r_elliprj(1 - x1, 1 - x2, mp.mpf(1), 1 - x3)
    return _arb("lauricella_fd", *args)


section("Hypergeometric functions")
add(
    "appell_f1",
    "a b1 b2 c x y",
    lambda a, b1, b2, c, x, y: mp.appellf1(a, b1, b2, c, x, y),
    D(*[U(-5, 5)] * 4, U(-0.5, 0.5), U(-10, 1), n=500),
    D(U(0.5, 2), U(-5, 5), U(-5, 5), U(3, 5), U(-0.5, 0.5), HYP2F1_FAR_NEG_X, n=500),
    correlated(
        D(Int(5, 16), LU(1e-7, 1e-2), n=100),
        "b1 t",
        lambda _r, b1, t: (5, b1, -2, 7, 1 - t, 1 - t * t),
        "a = 5, b\u2082 = -2, c = 7",
        "x = 1 - t, y = 1 - t\u00b2",
    ),
    correlated(
        D(*[U(-5, 5)] * 4, U(-0.5, 0.5), n=500),
        "a b1 b2 c x",
        lambda _r, a, b1, b2, c, x: (a, b1, b2, c, x, x),
        "y = x",
    ),
    cpp=False,
)
add(
    "lauricella_fd",
    "a b1 b2 b3 c x1 x2 x3",
    r_lauricella_fd,
    D(*[U(-5, 5)] * 5, *[U(-10, 0.9)] * 3, n=500),
    correlated(
        D(*[LU(1, 1000)] * 5, *[U(-0.5, 0.5)] * 3, n=500),
        "a b1 b2 b3 d x1 x2 x3",
        lambda _r, *v: (*v[:4], v[0] + v[4], *v[5:]),
        "c = a + d",
    ),
    correlated(
        D(*[LU(1e-3, 1e8, -1)] * 3, n=500),
        "x1 x2 x3",
        lambda _r, x1, x2, x3: (1.5, 0.5, 0.5, 1, 2.5, x1, x2, x3),
        "a = 3/2, b\u2081 = b\u2082 = 1/2, b\u2083 = 1, c = 5/2",
    ),
    cpp=False,
)
add(
    "mittag_leffler",
    "alpha beta z",
    lambda a, b, z: _arb("mittag_leffler", a, b, z),
    D(LU(1.5, 4), U(-5, 5), U(-1000, 1000), n=250),
    D(LU(0.1, 1.5), U(-5, 5), LU(1e-3, 1, 0), n=250),
    D(
        LU(0.1, 1.5),
        U(0.5, 2),
        LU(1e-3, 1000, -1),
        n=250,
        edges=((0.1, 1, -1000), (0.5, 0.5, -1000), (1.5, 1.5, -1e-3), (1.5, 1, -1000)),
    ),
    cpp=False,
)
add(
    "mittag_leffler#c",
    "alpha beta re im",
    lambda *args: mp.mpc(_arb_ball(_mittag_leffler, args, mp.mp.prec)),
    D(LU(1.5, 4), U(-5, 5), U(-500, 500), U(-500, 500), n=250),
    D(LU(0.1, 1.5), U(-5, 5), U(-0.7, 0.7), U(-0.7, 0.7), n=250),
    D(LU(0.5, 1.5), U(-15, 0), U(-10, 10), U(-10, 10), n=250),
    D(U(1, 1), Int(-15, 0), U(-5, 5), U(-5, 5), n=250),
    complex=True,
    cpp=False,
)
add("hyp0f0", "z", r_hyp0f0, D(U(-700, 700)), cpp=False)
add("hyp1f0", "a z", r_hyp1f0, D(U(-10, 10), U(-10, 1)), cpp=False)
add("hyp0f1", "b z", r_hyp0f1, D(LU(1e-3, 1e6, 0), LU(1e-3, 1e6, 0)), note="osc_hyp0f1")
add(
    "hyp0f0#c",
    "re im",
    _c(mp.exp),
    D(U(-700, 700), U(-700, 700), n=5000),
    complex=True,
    cpp=False,
)
add(
    "hyp1f0#c",
    "a re im",
    c_hyp1f0,
    D(U(-10, 10), U(-10, 10), U(-10, 10), n=5000),
    complex=True,
    cpp=False,
)
add(
    "hyp0f1#c",
    "b re im",
    c_hyp0f1,
    D(LU(1e-3, 100, 0), U(-50, 50), U(-50, 50), n=5000),
    D(LU(100, 1e4, 0), U(-50, 50), U(-50, 50), n=2000),
    complex=True,
    note="osc_hyp0f1_c",
)
add(
    "hyp1f1",
    "a b x",
    _osc_hyp1f1,
    D(U(-20, 20), U(-20, 20), U(-50, 50), n=5000),
    D(LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0), n=2000),
    hyp1f1_terminating("x", U(-50, 50), 2000, adjacent=False),
    hyp1f1_terminating("x", U(-50, 50), 2000, adjacent=True),
    D(U(1, 50), U(-20, -0.5), U(20, 200), n=2000),
    D(LU(1e3, 1e5, -1), U(0.5, 10), U(0, 100), n=1000),
    timeout=60,
    note="zeros_c",
)
add(
    "hypu",
    "a b x",
    r_hypu,
    D(U(-10, 10), U(-10, 10), U(0, 50), n=2000),
    D(LU(1e-3, 100, 0), LU(1e-3, 100, 0), LU(1e-3, 1e3), n=2000),
    D(U(171, 220), U(10, 80), LU(1e-5, 1), n=2000),
    D(Int(-30, -1), U(-10, 10), LU(1e-2, 50), n=2000),
    D(Int(-20, 20), U(-10, 0.9), U(0, 0), n=1000),
    timeout=60,
    note="zeros_c",
)
# Hydrogen-like bound states: a = 1/2 + mu - kappa = 1 - j.
whittaker_hydrogen: Final = correlated(
    D(Int(0, 19), Int(1, 20), LU(1e-3, 100), n=500),
    "l j z",
    lambda _, l, j, z: (l + j, l + 0.5, z),
    "\u03ba = l + j",
    "\u03bc = l + 1/2",
)
for name in ("whittaker_m", "whittaker_w"):
    add(
        name,
        "kappa mu z",
        lambda kappa, mu, z, name=name: _arb(name, kappa, mu, z),
        D(U(-10, 10), U(-10, 10), LU(1e-3, 50), n=1000),
        D(U(-10, 10), U(-10, 10), LU(50, 1000), n=1000),
        whittaker_hydrogen,
        cpp=False,
    )
for name, ref in (("whittaker_m#c", c_whittaker_m), ("whittaker_w#c", c_whittaker_w)):
    add(
        name,
        "kappa mu re im",
        ref,
        D(U(-10, 10), U(-5, 5), U(-20, 20), U(-20, 20), n=1000),
        complex=True,
        cpp=False,
    )
add(
    "hyp2f1",
    "a b c x",
    _osc_hyp2f1,
    D(U(-10, 10), U(-10, 10), U(-10, 10), U(-1, 1), n=5000),
    D(LU(1e-3, 100, 0), LU(1e-3, 100, 0), LU(1e-3, 100, 0), U(-10, 1), n=2000),
    D(LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0), U(-10, 1), n=1000),
    D(U(-10, 10), U(-10, 10), U(-10, 10), HYP2F1_FAR_NEG_X, n=2000, note="arb"),
    correlated(
        D(U(-5, 5), U(-5, 5), Int(-10, -1), HYP_DELTA, U(-1, 0.95), n=2000),
        "a b j d x",
        lambda _r, a, b, j, d, x: (a, b, j + d, x),
        "c = j + d",
    ),
    D(Int(-30, 0), U(-5, 5), Offset(0.5, Int(0, 9)), U(-10, 1), n=2000),
    correlated(
        D(U(-5, 5), HYP_DELTA, U(-5, 5), U(-10, -1), n=2000),
        "a d c x",
        lambda _r, a, d, c, x: (a, a + d, c, x),
        "b = a + d",
    ),
    D(U(0.5, 20), U(0.5, 20), U(41, 60), U(1, 1), n=1000),
    D(U(0.5, 5), U(500, 2000), U(501, 2001), U(-5, -1), n=1000),
    timeout=60,
    note="zeros_c",
)
add(
    "hyp3f2",
    "a1 a2 a3 b1 b2 z",
    r_hyppfq,
    D(*[U(-10, 10)] * 5, U(-1, 1), n=5000),
    D(*[LU(1e-3, 100, 0)] * 5, U(-10, 1), n=2000),
    D(Int(-30, -1), *[U(-10, 10)] * 4, U(-10, 10), n=2000),
    D(*[U(0.1, 2)] * 3, *[U(3.5, 6)] * 2, U(1, 1), n=500),
    cpp=False,
    timeout=60,
    note="nan",
)
add(
    "hyp2f2",
    "a1 a2 b1 b2 z",
    r_hyp2f2,
    D(*[U(-10, 10)] * 4, U(-30, 30), n=5000),
    D(*[U(-10, 10)] * 4, LU(1e-3, 1e3, 0), n=2000),
    D(*[LU(1e-3, 100, 0)] * 4, LU(1e-3, 1e3, 0), n=2000),
    D(Int(-30, -1), *[U(-10, 10)] * 3, U(-30, 30), n=1000),
    cpp=False,
    timeout=60,
    note="nan",
)
add(
    "hyp1f2",
    "a b1 b2 z",
    r_hyp1f2,
    D(*[U(-10, 10)] * 3, U(-225, 225), n=5000),
    D(*[U(-10, 10)] * 3, LU(1e-3, 1e6, 0), n=2000),
    D(*[LU(1e-3, 100, 0)] * 3, LU(1e-3, 1e6, 0), n=2000),
    D(Int(-30, -1), *[U(-10, 10)] * 2, U(-225, 225), n=1000),
    cpp=False,
    timeout=60,
    note="nan",
)
add(
    "hyp0f2",
    "b1 b2 z",
    r_hyp0f2,
    D(*[U(-10, 10)] * 2, LU(1e-3, 1e8, 0), n=2000),
    D(*[LU(1e-3, 100, 0)] * 2, LU(1e-3, 1e8, 0), n=2000),
    cpp=False,
    timeout=60,
    note="nan",
)
add(
    "hyp2f0",
    "a1 a2 z",
    r_hyp2f0,
    D(*[U(-10, 10)] * 2, LU(1e-3, 1e6, -1), n=2000),
    D(*[LU(1e-3, 100, 0)] * 2, LU(1e-3, 1e6, -1), n=2000),
    D(*[U(-100, 0)] * 2, LU(1e-3, 10, -1), n=2000),
    cpp=False,
    timeout=60,
    note="nan",
)
for name, args in [
    ("hyppfq#4f3", "a1 a2 a3 a4 b1 b2 b3 z"),
    ("hyppfq#5f4", "a1 a2 a3 a4 a5 b1 b2 b3 b4 z"),
    ("hyppfq#6f5", "a1 a2 a3 a4 a5 a6 b1 b2 b3 b4 b5 z"),
    ("hyppfq#8f7", "a1 a2 a3 a4 a5 a6 a7 a8 b1 b2 b3 b4 b5 b6 b7 z"),
]:
    params = len(args.split()) - 1
    add(
        name,
        args,
        r_hyppfq,
        D(*[U(-10, 10)] * params, U(-1, 1), n=2000),
        D(*[LU(1e-3, 100, 0)] * params, U(-10, 1), n=2000),
        cpp=False,
        timeout=60,
        note="none",
    )
add(
    "hyppfq#2f0",
    "a1 a2 z",
    r_hyp2f0,
    D(*[U(-100, 0)] * 2, LU(1e-3, 10, -1), n=2000, call="hyppfq2"),
    cpp=False,
    timeout=60,
    note="none",
)
for p, args in [
    (3, "a1 a2 a3 z"),
    (3, "a1 a2 a3 b z"),
    (4, "a1 a2 a3 a4 z"),
    (4, "a1 a2 a3 a4 b z"),
    (4, "a1 a2 a3 a4 b1 b2 z"),
]:
    params, call = len(args.split()) - 1, f"hyppfq{p}"
    add(
        f"hyppfq#{p}f{params - p}",
        args,
        r_hyppfq_borel(p),
        D(*[U(-10, 10)] * params, LU(1e-3, 1e6, -1), n=1000, call=call),
        D(*[LU(1e-3, 100, 0)] * params, LU(1e-3, 1e6, -1), n=1000, call=call),
        cpp=False,
        timeout=60,
        note="none",
    )
for p, args, zmax in [
    (3, "a1 a2 a3 b1 b2 b3 z", 1e3),
    (2, "a1 a2 b1 b2 b3 z", 1e6),
    (1, "a b1 b2 b3 z", 1e8),
    (0, "b1 b2 b3 z", 1e8),
]:
    params, call = len(args.split()) - 1, f"hyppfq{p}"
    name = f"hyppfq#{p}f{params - p}"
    add(
        name,
        args,
        r_hyppfq_arb(name),
        D(*[U(-10, 10)] * params, LU(1e-3, zmax, 0), n=2000, call=call),
        D(*[LU(1e-3, 100, 0)] * params, LU(1e-3, zmax, 0), n=2000, call=call),
        cpp=False,
        timeout=60,
        note="none",
    )
add(
    "hyp1f1#c",
    "a b re im",
    c_hyp1f1,
    D(U(-10, 10), U(-10, 10), U(-20, 20), U(-20, 20), n=2000),
    hyp1f1_terminating("re im", U(-20, 20), 1500, adjacent=False),
    hyp1f1_terminating("re im", U(-20, 20), 1500, adjacent=True),
    D(U(-10, 10), U(0.5, 10), U(-50, -5), LU(1e-14, 1e-8, 0), n=2000),
    complex=True,
    timeout=60,
)
add(
    "hypu#c",
    "a b re im",
    c_hypu,
    D(U(-10, 10), U(-10, 10), U(-20, 20), U(-20, 20), n=2000),
    correlated(
        D(U(-10, 10), U(-10, 10), LU(20, 1000), U(-math.pi, math.pi), n=1000),
        "a b ρ θ",
        lambda _r, a, b, rho, theta: (
            a,
            b,
            rho * math.cos(theta),
            rho * math.sin(theta),
        ),
        "z = ρ exp(iθ)",
    ),
    D(U(-10, 10), U(-10, 10), U(-50, 0), LU(1e-10, 1e-2, 0), n=1000),
    D(U(-10, 10), Int(-10, 10), U(-20, 20), U(-20, 20), n=1000),
    correlated(
        D(U(-10, 10), Int(-10, 10), HYP_DELTA, U(-20, 20), U(-20, 20), n=1000),
        "a j d re im",
        lambda _r, a, j, d, re, im: (a, j + d, re, im),
        "b = j + d",
    ),
    complex=True,
    cpp=False,
    timeout=60,
)
add(
    "hyp2f1#c",
    "a b c re im",
    c_hyp2f1,
    D(U(-5, 5), U(-5, 5), U(-5, 5), U(-2, 2), U(-2, 2), n=2000),
    correlated(
        D(
            U(-5, 5),
            U(-5, 5),
            Int(-3, 3),
            HYP_DELTA,
            HYP2F1_CUT_RE,
            HYP2F1_CUT_IM,
            n=1500,
            note="arb",
        ),
        "a b j d re im",
        lambda _r, a, b, j, d, re, im: (a, b, a + b + j + d, re, im),
        "c - a - b = j + d",
    ),
    correlated(
        D(U(-5, 5), U(1, 40), U(-30, -0.5), U(0, 1), U(-math.pi, math.pi), n=2000),
        "a b c ρ θ",
        lambda _r, a, b, c, rho, theta: (
            a,
            b,
            c,
            rho * math.cos(theta),
            rho * math.sin(theta),
        ),
        "z = ρ exp(iθ)",
    ),
    correlated(
        D(
            U(-100, 50),
            U(-100, 0),
            Int(-3, 3),
            Int(0, 1),
            HYP_DELTA,
            LU(0.2, 4),
            U(-math.pi / 2, math.pi / 2),
            n=2000,
        ),
        "a b j e d ρ θ",
        # a and b on the grid of 2^-45, so that a + b + j (< 2^8 in magnitude) is exact
        lambda _r, a, b, j, e, d, rho, theta: (
            a := math.ldexp(round(math.ldexp(a, 45)), -45),
            b := math.ldexp(round(math.ldexp(b, 45)), -45),
            a + b + j + e * d,
            1 + rho * math.cos(theta),
            rho * math.sin(theta),
        ),
        "c - a - b = j + e d",
        "z = 1 + ρ exp(iθ)",
    ),
    D(U(-20, -1), U(5, 30), U(0.1, 5), U(0.2, 0.7), U(-0.5, 0.5), n=2000),
    D(U(0.1, 5), U(-20, -5), U(-30, -10), U(-1, 1), U(0.5, 2), n=2000),
    complex=True,
    timeout=60,
)

section("Coulomb wave functions", 3)


def _osc_coulomb(name: str, other: str, l: mp.mpf, eta: mp.mpf, rho: mp.mpf) -> RealRef:
    """Use the modulus sqrt(F^2 + G^2), or that of the derivatives, as error scale beyond the
    turning point (DLMF 33.2.2), where F and G oscillate."""
    f = _arb(name, l, eta, rho)
    if rho > eta + require_mpf(mp.sqrt(eta**2 + l * (l + 1))):
        return (f, require_mpf(mp.hypot(f, _arb(other, l, eta, rho))))
    return f


for name, other, note in [
    ("coulomb_f", "coulomb_g", "osc_coulomb"),
    ("coulomb_g", "coulomb_f", "osc_coulomb"),
    ("coulomb_f_prime", "coulomb_g_prime", "osc_coulomb_prime"),
    ("coulomb_g_prime", "coulomb_f_prime", "osc_coulomb_prime"),
]:
    add(
        name,
        "l eta rho",
        lambda l, eta, rho, name=name, other=other: _osc_coulomb(
            name, other, l, eta, rho
        ),
        D(Int(0, 50), U(-50, 50), LU(1e-3, 1e3), n=2000),
        D(U(0, 50), U(-50, 50), LU(1e-3, 1e3), n=1000),
        D(Int(0, 10), U(-10, 10), U(0, 100), n=1000),
        cpp=False,
        note=f"arb {note}",
    )


section("Parabolic cylinder functions")
for f in ["pbdv", "pbvv"]:
    for seq in ["", "_seq"]:
        extra_pc: tuple[Domain, ...] = ()
        if not seq:
            extra_pc = (
                (D(U(-20, -0.5), U(4, 25), n=2000),)
                if f == "pbdv"
                else (D(U(10, 20), U(7.5, 10), n=2000),)
            )
        for i in range(2):
            add(
                f"{f}{seq}.{i}",
                "v x",
                lambda v, x, f=f, i=i: _cylinder(v, x, i, f == "pbvv"),
                # the sequences have non-negative orders
                D(U(-10 if not seq else 0, 10), U(-10, 10), n=2000),
                D(
                    LU(CYLINDER_LARGE_ORDER, 300, 0 if not seq else 1),
                    U(-60, 60),
                    n=2000,
                ),
                *extra_pc,
                note="zeros_c" + (" seq" if seq else ""),
            )

for i in range(2):
    add(
        f"pbwa.{i}",
        "a x",
        lambda a, x, i=i: r_pbwa(a, x)[i],
        D(U(-5, 5), U(-5, 5), n=2000),
        D(U(-20, 20), U(-20, 20), n=2000),
        D(
            sampler=lambda r: (
                a := r.uniform(22, 64),
                2 * math.sqrt(a) * r.uniform(0.98, 1.02),
            ),
            label="a in [22, 64], x/(2 sqrt(a)) in [0.98, 1.02]",
            pretty=f"{nobreak('a', IN, '[22, 64]')}, "
            + nobreak(f"x/(2{SQRT}a)", IN, "[0.98, 1.02]"),
            n=2000,
        ),
        note="zeros_c",
    )
for i in range(2):
    add(
        f"pbdn_seq.{i}",
        "n re im",
        lambda n, re, im, i=i: c_pbdn(n, re, im)[i],
        D(Int(0, 20), U(-10, 10), U(-10, 10), n=2000),
        D(Int(-20, -1), U(-10, 10), U(-10, 10), n=2000),
        D(Int(0, 100), U(-30, 30), U(-30, 30), n=1000),
        complex=True,
        note="seq",
    )

section("Mathieu functions")


def mathieu_coef_domain(odd: int, q: Dist) -> Domain:
    """(m, q, k) with k the index of one of the first floor(m / 2) + 7 coefficients, which the
    output has for every q."""
    m = Int(odd, 30)

    def sampler(r: Random) -> tuple[float, float, int]:
        order = m.sample(r)
        return order, q.sample(r), r.randint(0, int(order) // 2 + 6)

    log = " (log)" if _is_log(q) else ""
    return D(
        sampler=sampler,
        label=f"m in {m.desc()}, q in {q.desc()}, k in {{0, ..., floor(m / 2) + 6}}",
        pretty=f"{nobreak('m', IN, m.pretty())}, {nobreak('q', IN, q.pretty())}{log}, "
        + nobreak("k", IN, f"{{0, {ELLIPSIS}, \u230am/2\u230b + 6}}"),
        n=2000,
    )


def mathieu_mod_domain(odd: int, hi: float, osc: bool, x: Dist = U(0, 3)) -> Domain:
    """(m, q, x) with q in [0, hi], where the modified Mathieu functions of order m oscillate,
    2 q cosh(2 x) > m^2 (about the characteristic value), or where they do not."""
    m, q = Int(odd, 30), U(0, hi)

    def sampler(r: Random) -> tuple[float, float, float]:
        while True:
            a = m.sample(r), q.sample(r), x.sample(r)
            if (2 * a[1] * math.cosh(2 * a[2]) > a[0] ** 2) == osc:
                return a

    cond = f"2q cosh 2x {'>' if osc else '<'} m\u00b2"
    return D(
        sampler=sampler,
        label=f"m in {m.desc()}, q in {q.desc()}, x in {x.desc()}, {cond}",
        pretty=f"{nobreak('m', IN, m.pretty())}, {nobreak('q', IN, q.pretty())}, "
        + f"{nobreak('x', IN, x.pretty())}, {nobreak(cond)}",
        n=2000,
    )


for odd, f, r in [(0, "mathieu_a", r_mathieu_a), (1, "mathieu_b", r_mathieu_b)]:
    add(
        f,
        "m q",
        r,
        D(Int(odd, 30), U(0, 10)),
        D(Int(odd, 30), U(0, 100)),
        D(Int(odd, 30), LU(1e-300, 1, 0)),
        D(Int(odd, 30), LU(100, 1e4, 0)),
        note="mathieu mathieu_cv zeros_c",
    )
for odd, f, r in [
    (0, "mathieu_cem", [r_mathieu_cem, r_mathieu_cemp]),
    (1, "mathieu_sem", [r_mathieu_sem, r_mathieu_semp]),
]:
    for i, ref in enumerate(r):
        add(
            f"{f}.{i}",
            "m q x",
            ref,
            D(Int(odd, 30), U(0, 10), U(-360, 360), n=2000),
            D(Int(odd, 30), U(0, 100), U(-360, 360), n=2000),
            D(Int(odd, 30), LU(1e-300, 1, 0), U(-360, 360), n=2000),
            D(Int(odd, 30), LU(100, 2000, 0), U(-360, 360), n=2000),
            note="mathieu_osc",
        )
for odd, f, r in [
    (0, "mathieu_ce", [r_mathieu_ce, r_mathieu_cep]),
    (1, "mathieu_se", [r_mathieu_se, r_mathieu_sep]),
]:
    for i, ref in enumerate(r):
        add(
            f"{f}.{i}",
            "m q x",
            ref,
            D(Int(odd, 30), U(0, 10), U(-2 * math.pi, 2 * math.pi), n=2000),
            D(Int(odd, 30), U(0, 100), U(-2 * math.pi, 2 * math.pi), n=2000),
            cpp=False,
            note="mathieu_osc",
        )
for odd, f in enumerate(["mathieu_modcem", "mathieu_modsem"]):
    for kind in (1, 2):
        for i in range(2):
            add(
                f"{f}{kind}.{i}",
                "m q x",
                lambda m, q, x, odd=odd, kind=kind, i=i: _mathieu_radial(
                    odd, kind, m, q, x, bool(i)
                ),
                mathieu_mod_domain(odd, 10, True),
                mathieu_mod_domain(odd, 10, False),
                mathieu_mod_domain(odd, 100, True),
                D(Int(odd, 30), LU(1e-10, 1e3), U(0, 3), n=2000),
                mathieu_mod_domain(odd, 10, True, U(-3, 0)),
                mathieu_mod_domain(odd, 10, False, U(-3, 0)),
                # orders up to 150 keep `km = qm(q) + m / 2` below its limit 251 for q <= 1000
                D(Int(31, 150), LU(1, 1e3), U(-3, 3), n=2000),
                *((D(Int(odd, 30), U(1, 50), U(3, 6), n=1000),) if kind == 1 else ()),
                note="mathieu_mod",
            )
for odd, f, r in [
    (0, "mathieu_even_coef", r_mathieu_even_coef),
    (1, "mathieu_odd_coef", r_mathieu_odd_coef),
]:
    add(
        f,
        "m q k",
        r,
        mathieu_coef_domain(odd, U(0, 10)),
        mathieu_coef_domain(odd, U(0, 100)),
        mathieu_coef_domain(odd, LU(1e-7, 1e3)),
        mathieu_coef_domain(odd, LU(1e-20, 1e-7)),
        note="mathieu_coef zeros_c",
    )

section("Spheroidal wave functions")
SW_N = 20  # the largest n; must match `SEGV_N` of the dump programs
# the context of `_sw_cv` for the samplers: mpmath's at 30 digits, but in gmpy2, which also rounds
# each operation correctly, and is faster
_SW_PREC: Final = dps_to_prec(30)
_SW_GMPY: Final = SimpleNamespace(
    dps=30, mpf=gmpy2.mpfr, sqrt=gmpy2.sqrt, fabs=abs, eps=math.ldexp(1.0, 1 - _SW_PREC)
)


def sw_domain(
    kd: int,
    c: Dist,
    x: Dist | None = None,
    cv: bool = False,
    n: int = 2000,
    cpp: bool = True,
) -> Domain:
    """(m, n, c, x) with m <= n <= SW_N: without x if it is None, and with the characteristic
    value rounded to f64 after c if `cv`. xsf crashes for large c, which needs `cpp=False`."""

    def sampler(r: Random) -> list[float]:
        deg, m = nm_nonneg(r, SW_N)
        args = [m, deg, c.sample(r)]
        if cv:
            with gmpy2.context(precision=_SW_PREC):
                g2 = kd * gmpy2.mpfr(args[2]) ** 2
                args.append(float(_sw_cv(m, deg, g2, _SW_GMPY)[0]))
        return args if x is None else [*args, x.sample(r)]

    dists = [("c", c)] if x is None else [("c", c), ("x", x)]
    return D(
        sampler=sampler,
        label=f"n in {{0, ..., {SW_N}}}, m in {{0, ..., n}}, "
        + ", ".join(f"{a} in {d.desc()}" for a, d in dists),
        pretty=f"{nobreak('n', IN, Int(0, SW_N).pretty())}, "
        + f"{nobreak('m', IN, f'{{0, {ELLIPSIS}, n}}')}, "
        + ", ".join(
            nobreak(a, IN, d.pretty()) + (" (log)" if _is_log(d) else "")
            for a, d in dists
        ),
        n=n,
        cpp=cpp,
    )


def sw_ref(
    r: Callable[[mp.mpf, mp.mpf, mp.mpf, mp.mpf, int], tuple[RealRef, RealRef]],
    kd: int,
    i: int,
    cv: bool,
) -> RefFn:
    """Output i of `r(m, n, c, x, kd)` as a function of (m, n, c, x), or of (m, n, c, cv, x)."""
    if cv:
        return lambda m, n, c, cv, x: r(m, n, c, x, kd)[i]
    return lambda m, n, c, x: r(m, n, c, x, kd)[i]


SW_C = (U(0, 10), U(10, 50))
SW_KD = (("prolate", 1), ("oblate", -1))
for seq in ("", "_seq"):
    for f, kd in SW_KD:
        add(
            f"{f}_segv{seq}",
            "m n c",
            lambda m, n, c, kd=kd: _sw_cv(int(m), int(n), kd * c * c, mp.mp)[0],
            *(sw_domain(kd, c) for c in SW_C),
            note=" ".join(k for k, on in [("sw_seq", seq), ("zeros_c", kd < 0)] if on),
        )
# the loop variables that only the nested loops below bind
x: Dist
cv: bool
for f, kd in SW_KD:
    x_rad = Offset(1, LU(1e-3, 10)) if kd == 1 else LU(1e-3, 10)
    for g, r, x, note in [
        ("aswfa", _sw_angular, U(-1, 1), "sw_ang"),
        ("radial1", _sw_rad1, x_rad, "sw_rad"),
        ("radial2", _sw_rad2, x_rad, "sw_rad"),
    ]:
        large_c: Domain = sw_domain(kd, LU(50, 1000), x, n=300, cpp=False)
        for cv in (False, True):
            extra_sw: tuple[Domain, ...] = ()
            if not cv and f == "prolate" and g == "radial2":
                extra_sw = (
                    sw_domain(kd, U(0.5, 10), Offset(1, LU(1e-6, 1e-4)), False, n=1000),
                )
            elif not cv and f == "prolate" and g == "radial1":
                extra_sw = (
                    sw_domain(kd, U(1, 20), LU(100, 1000), False, n=1000),
                    sw_domain(kd, U(0.5, 10), Offset(1, LU(1e-6, 1e-4)), False, n=1000),
                )
            elif not cv and f == "oblate" and g == "radial2":
                extra_sw = (
                    sw_domain(kd, U(50, 85), x, False, n=1000),
                    sw_domain(kd, U(0.5, 5), U(0, 0), False, n=1000),
                )
            if not cv:
                extra_sw += (large_c,)
            for i in range(2):
                add(
                    f"{f}_{g}{'' if cv else '_nocv'}.{i}",
                    "m n c cv x" if cv else "m n c x",
                    sw_ref(r, kd, i, cv),
                    *(sw_domain(kd, c, x, cv) for c in SW_C),
                    *extra_sw,
                    note=f"{note} sw_cv" if cv else note,
                )

section("Kelvin functions")
KELVIN = ("ber", "bei", "ker", "kei", "berp", "beip", "kerp", "keip")


def kelvin_domains(pos: bool) -> tuple[Domain, Domain]:
    """The domains of x, which those of ker and kei and their derivatives keep positive."""
    return D(U(0, 20) if pos else U(-20, 20)), D(LU(1e-300, 1e3, 1 if pos else 0))


for i, f in enumerate(KELVIN):
    add(
        f,
        "x",
        lambda x, i=i: _kelvin(i, x),
        *kelvin_domains(f.startswith("k")),
        note="kelvin",
    )
# Be, Ke, Be', and Ke', of the real and imaginary parts above
for j in range(4):
    add(
        f"kelvin.{j}",
        "x",
        lambda x, j=j: mp.mpc(*_kelvin_pair(j, x)),
        *kelvin_domains(j % 2 == 1),
        complex=True,
    )

for i, f in enumerate(KELVIN):
    add(
        f"{f}_zeros",
        "k",
        lambda k, i=i: _kelvin_zero(i, k),
        each_k(200),
        note="zeros_k",
    )

section("Combinatorics")
add("perm", "n k", r_ff, D(U(0, 100), Int(0, 30)), cpp=False)
stirling_domain = D(
    sampler=lambda r: (n := r.randint(0, 150), r.randint(0, n)),
    label="n in {0, ..., 150}, k in {0, ..., n}",
    pretty=f"{nobreak('n', IN, Int(0, 150).pretty())}, {nobreak('k', IN, f'{{0, {ELLIPSIS}, n}}')}",
)
add("stirling1", "n k", r_stirling1, stirling_domain, cpp=False)
add("stirling2", "n k", r_stirling2, stirling_domain)

# The dump programs evaluate the integer functions in u64, where overflow wraps around.
U64_BITS: Final = 64
U64_END: Final = 2**U64_BITS


def fits_u64(
    inputs: Domain, args: str, f: str, ref: Callable[[float, float], mp.mpf]
) -> Domain:
    """`inputs`, resampled until the result of `f` fits in u64."""

    def transform(r: Random, *a: float) -> tuple[float, ...]:
        while ref(*a) >= U64_END:
            a = inputs.sample(r)
        return a

    relation = f"{f}({', '.join(args.split())}) < 2{str(U64_BITS).translate(SUP)}"
    return correlated(inputs, args, transform, relation)


def each_u64(ref: Callable[[int], mp.mpf]) -> Domain:
    """Each n from 0 for which `ref(n)` fits in u64."""
    return each_k(next(n for n in count() if ref(n + 1) >= U64_END), lo=0)


add(
    "comb",
    "n k",
    r_comb,
    fits_u64(stirling_domain, "n k", "comb", r_comb),
    cpp=False,
    note="u64",
)
add(
    "comb_rep",
    "n k",
    r_comb_rep,
    fits_u64(D(Int(0, 150), Int(0, 150)), "n k", "comb_rep", r_comb_rep),
    cpp=False,
    note="u64",
)

section("Integer sequences")
integer_sequences: list[tuple[str, Callable[[mp.mpf | int], mp.mpf]]] = [
    ("partition", r_partition),
    ("bell", r_bell),
    ("catalan", r_catalan),
    ("fibonacci", lambda n: mp.fib(n)),
    ("lucas", r_lucas),
]
for f, r in integer_sequences:
    add(f, "n", r, each_u64(r), cpp=False, note="u64")
add("busy_beaver", "n", r_busy_beaver, each_k(5, lo=0), cpp=False, note="u64")

section("Factorials")
factorial_domain: Final = each_u64(r_factorial)
multifactorial_domain: Final = fits_u64(
    D(Int(0, 100), Int(1, 10)), "n k", "multifactorial", r_multifactorial
)
for f, args, r, dom in [
    ("factorial", "n", r_factorial, factorial_domain),
    ("factorial_checked", "n", r_factorial, factorial_domain),
    ("hyperfactorial", "n", r_hyperfactorial, each_u64(r_hyperfactorial)),
    ("multifactorial", "n k", r_multifactorial, multifactorial_domain),
    ("multifactorial_checked", "n k", r_multifactorial, multifactorial_domain),
    ("superfactorial", "n", r_superfactorial, each_u64(r_superfactorial)),
]:
    add(f, args, r, dom, cpp=False, note="u64")


def expn_transition_domain(call: str = "") -> Domain:
    return D(
        sampler=lambda r: (
            nu := r.uniform(-1000, -128),
            1 - nu + r.random() * math.sqrt(1 - nu),
        ),
        label="nu in [-1000, -128], x in [a, a + sqrt(a)], a = 1 - nu",
        pretty=f"{GREEK['nu']} {IN} [{MINUS}1000, {MINUS}128], "
        f"x {IN} [a, a + {SQRT}a], a = 1 {MINUS} {GREEK['nu']}",
        call=call,
    )


section("Exponential integrals")
add("expi", "x", r_expi, D(U(-20, 20)), D(LU(1e-300, 700, 0)))
add("expn", "n x", r_expn, D(Int(0, 10), U(0, 50)), D(Int(0, 1000), LU(1e-300, 700)))
add(
    "expn#real",
    "nu x",
    r_expn_real,
    D(U(-5, 20), U(0, 50), call="expn_real"),
    D(U(-5, 20), LU(1e-300, 700), call="expn_real"),
    D(U(20, 1000), LU(1e-12, 700), call="expn_real"),
    expn_transition_domain(call="expn_real"),
    D(U(-1000, -128), U(1, 700), call="expn_real"),
    cpp=False,
    note="arb",
)
add("exp1", "x", r_exp1, D(U(0, 20)), D(LU(1e-300, 750)))
add("scaled_exp1", "x", r_scaled_exp1, D(U(0, 20)), D(LU(1e-300, 1e300)))
add(
    "scaled_expn",
    "nu x",
    r_scaled_expn,
    D(U(-5, 20), U(0, 50)),
    D(U(-5, 20), LU(1e-300, 1e300)),
    D(U(20, 1000), LU(1e-12, 1e5)),
    expn_transition_domain(),
    cpp=False,
    note="arb",
)
add(
    "scaled_expn#u32",
    "n x",
    r_scaled_expn,
    D(Int(0, 20), LU(0.01, 50), n=2000, call="scaled_expn_u32"),
    cpp=False,
    note="arb",
)
for f, r in [("exp1", mp.e1), ("expi", mp.ei)]:
    add(f"{f}#c", "re im", _c(r), CZ, complex=True)
add(
    "logint",
    "x",
    lambda x: _arb("logint", x),
    D(U(0, 3), n=2000),
    D(LU(1e-300, 1e300), n=2000),
    cpp=False,
    note="arb",
)
add(
    "offset_logint",
    "x",
    lambda x: _arb("offset_logint", x),
    D(U(2, 4), n=2000),
    D(LU(2, 1e300), n=2000),
    cpp=False,
    note="arb",
)

section("Fermi-Dirac and Bose-Einstein integrals")


def fermi_dirac_domain(x: Dist) -> Domain:
    log = " (log)" if _is_log(x) else ""
    return D(
        sampler=lambda r: (r.choice((-0.5, 0.5, 1.5)), x.sample(r)),
        label=f"j in {{-1/2, 1/2, 3/2}}, x in {x.desc()}",
        pretty=f"{nobreak('j', IN, f'{{{MINUS}1/2, 1/2, 3/2}}')}, "
        + f"{nobreak('x', IN, x.pretty())}{log}",
    )


add(
    "fermi_dirac_integral",
    "j x",
    lambda j, x: _arb("fermi_dirac_integral", j, x),
    fermi_dirac_domain(U(-50, 50)),
    fermi_dirac_domain(LU(1e-8, 700, 0)),
    D(U(-5, 10), U(-50, 50)),
    D(U(-5, 10), LU(1e-8, 1e30, 0)),
    cpp=False,
    note="arb",
)

add(
    "bose_einstein_integral",
    "j x",
    lambda j, x: _arb("bose_einstein_integral", j, x),
    D(U(-0.9, 5), LU(1e-15, 1, -1), n=2000),
    D(U(-0.9, 5), U(-50, 0), n=2000),
    D(U(-0.9, 5), U(-750, -50), n=2000),
    cpp=False,
    note="arb",
)

section("Bernoulli and Euler numbers and polynomials")
for f, r in [("bernoulli", r_bernoulli), ("euler", r_euler)]:
    add(f, "n", r, each_k(ZEROS_N - 1, 0), note="numbers")
bernoulli_euler_polys: list[tuple[str, Callable[[mp.mpf, mp.mpf], mp.mpf]]] = [
    ("eval_bernoulli", lambda n, x: _arb("eval_bernoulli", n, x)),
    ("eval_euler", lambda n, x: _arb("eval_euler", n, x)),
]
for f, r in bernoulli_euler_polys:
    add(
        f,
        "n x",
        r,
        D(Int(0, 50), U(-10, 10), n=2000),
        D(ILU(1, 1000), U(0, 1), n=2000),
        D(Int(1, 50), LU(10, 1e12, 0), n=2000),
        cpp=False,
        note="arb",
    )

section("Zeta functions")
add(
    "zeta",
    "x q",
    r_hurwitz_zeta,
    D(U(1, 20), U(0, 10)),
    D(Offset(1, LU(1e-15, 1e3)), LU(1e-300, 1e300)),
)
add(
    "zeta#c",
    "re im q",
    c_zeta,
    D(
        U(-3, 3),
        U(-10, 10),
        Int(1, 1),
        n=2000,
        label="re in [-3, 3], im in [-10, 10], q = 1",
        pretty=f"{nobreak('Re z', IN, U(-3, 3).pretty())}, "
        f"{nobreak('Im z', IN, U(-10, 10).pretty())}, q = 1",
    ),
    D(
        U(1.5, 10),
        Int(0, 0),
        U(1.5, 5),
        n=2000,
        label="re in [1.5, 10], im = 0, q in [1.5, 5]",
        pretty=f"{nobreak('Re z', IN, U(1.5, 10).pretty())}, Im z = 0, "
        f"{nobreak('q', IN, U(1.5, 5).pretty())}",
    ),
    D(
        U(-3, 3),
        U(-10, 10),
        U(5e-324, 10),
        n=2000,
        label="re in [-3, 3], im in [-10, 10], q in (0, 10]",
        pretty=f"{nobreak('Re z', IN, U(-3, 3).pretty())}, "
        f"{nobreak('Im z', IN, U(-10, 10).pretty())}, {nobreak('q', IN, '(0, 10]')}",
    ),
    D(
        U(0.5, 0.5),
        LU(1, 1e4, 0),
        U(5e-324, 1),
        n=2000,
        label="re = 0.5, |im| in [1, 1e4] (log), q in (0, 1]",
        pretty=f"{nobreak('Re z = 0.5')}, {nobreak('Im z', IN, LU(1, 1e4, 0).pretty())} (log), "
        f"{nobreak('q', IN, '(0, 1]')}",
    ),
    cpp=False,
    complex=True,
)
add(
    "riemann_zeta",
    "x",
    r_riemann_zeta,
    D(U(-20, 20)),
    D(LU(1e-300, 1e3, 0)),
    note="zeros",
)
add(
    "riemann_zeta#c",
    "re im",
    c_riemann_zeta,
    CZ,
    D(U(-20, 20), LU(20, 1e3, 0), n=5000),
    D(U(-2, 4), U(100, 1000), n=1000),
    complex=True,
)
add("zetac", "x", r_zetac, D(U(-20, 20)), D(LU(1e-300, 1e3, 0)), note="zeros")
add(
    "riemann_r",
    "x",
    lambda x: _arb("riemann_r", x),
    D(LU(1e-300, 1), n=500),
    D(U(1, 1000), n=2000),
    D(LU(1, 1e300), n=500),
    cpp=False,
    note="arb",
)
add(
    "riemann_siegel_theta",
    "t",
    lambda t: _arb("riemann_siegel_theta", t),
    D(U(0, 100), n=2000),
    D(LU(1e-15, 1e15, 0), n=2000),
    cpp=False,
    note="arb zeros",
)
add(
    "riemann_siegel_z",
    "t",
    lambda t: _arb("riemann_siegel_z", t),
    D(U(0, 100), n=2000),
    D(U(100, 1e4), n=2000),
    D(LU(1e4, 1e12), n=500),
    cpp=False,
    note="arb zeros",
)
for name, ref in [
    ("dirichlet_eta", r_dirichlet_eta),
    ("dirichlet_beta", r_dirichlet_beta),
]:
    add(
        name,
        "s",
        ref,
        D(U(-20, 20)),
        D(Offset(1, LU(2.0**-53, 1), -1)),
        D(Offset(1, LU(2.0**-52, 1))),
        D(LU(20, 1e3)),
        cpp=False,
        note="arb",
    )
dirichlet_l_refs: list[tuple[int, str, Callable[[mp.mpf, mp.mpf], Value]]] = [
    (3, "dirichlet_l", lambda s, k: _arb("dirichlet_l", s, k)),
    (5, "dirichlet_l#c", lambda s, k: _acb(_arb_dirichlet_l5, s, k)),
]
for modulus, name, reference in dirichlet_l_refs:
    add(
        name,
        "s k",
        reference,
        D(U(-20, 20), U(modulus, modulus), n=2000),
        D(Offset(1, LU(2.0**-52, 1), -1), U(modulus, modulus), n=2000),
        D(Offset(1, LU(2.0**-52, 1)), U(modulus, modulus), n=2000),
        D(LU(20, 1e3), U(modulus, modulus), n=2000),
        complex=modulus == 5,
        cpp=False,
        note="arb",
    )
add(
    "dirichlet_l#complex",
    "re im k",
    lambda re, im, k: _acb(flint.dirichlet_char(int(k), 2).l, mp.mpc(re, im)),
    *(
        d
        for k in (3, 5)
        for d in (
            D(U(0.5, 0.5), LU(1, 1e3), U(k, k), n=2000),
            D(U(-10, 10), U(-50, 50), U(k, k), n=2000),
            D(U(1, 1), LU(1e-10, 1e-2), U(k, k), n=2000),
        )
    ),
    complex=True,
    cpp=False,
    note="arb",
)
add(
    "dedekind_zeta",
    "s D",
    lambda s, d: _arb("dedekind_zeta", s, d),
    *(D(U(-30, 30), U(d, d), n=2000) for d in (-4, 5)),
    cpp=False,
    note="arb",
)
add(
    "dedekind_zeta#c",
    "re im D",
    lambda re, im, d: _acb(_arb_dedekind_zeta, mp.mpc(re, im), d),
    *(D(U(0, 1), LU(1, 1e3), U(d, d), n=2000) for d in (-4, 5)),
    complex=True,
    cpp=False,
    note="arb",
)
add(
    "epstein_zeta",
    "s a b c",
    lambda s, a, b, c: _arb("epstein_zeta", s, a, b, c),
    D(U(-10, 20), U(1, 10), U(-1, 1), U(1, 10), n=1000),
    D(U(0, 1), U(1, 1), U(-1, 1), LU(1, 1e6), n=1000),
    D(Offset(0.5, LU(1e-15, 0.1, 0)), U(1, 1), U(-1, 1), LU(1, 1e300), n=1000),
    cpp=False,
    note="arb",
)
add(
    "lerch_phi",
    "z s a",
    lambda z, s, a: _arb("lerch_phi", z, s, a),
    D(U(-1, 1), U(-10, 20), LU(1e-3, 100), n=2000, note="zeros_c"),
    D(Offset(1, LU(2.0**-53, 0.1), -1), U(-10, 20), LU(1e-3, 100), n=2000),
    D(Offset(-1, LU(2.0**-53, 0.1)), U(-10, 20), LU(1e-3, 100), n=2000, note="zeros_c"),
    D(U(-1, -1), U(-10, 20), LU(1e-3, 100), n=2000, note="zeros_c"),
    D(U(1, 1), Offset(1, LU(2.0**-52, 19)), LU(1e-3, 100), n=2000),
    D(U(-1, 0), Int(-10, 0), LU(1e-3, 100), n=2000, note="zeros_c"),
    D(U(-1, 0), U(-40, -10), LU(1e-3, 10), n=2000, note="zeros_c"),
    cpp=False,
    note="arb",
)

section("Harmonic numbers", 3)
add(
    "gen_harmonic",
    "n a",
    r_gen_harmonic,
    D(Int(1, 1000), U(-5, 5)),
    D(ILU(1, 10**15), Offset(1, LU(1e-2, 20))),
)
add(
    "gen_harmonic#large",
    "n a",
    r_gen_harmonic_large,
    D(ILU(1, 10**15), U(-5, 1), n=2000, cpp=False),
    note="harmonic_large",
)


def ngh_sampler(r: Random) -> tuple[int, int, int, float]:
    n = r.randint(1, 1000)
    j = r.randint(1, n)
    return j, r.randint(j, n), n, r.uniform(-5, 5)


def ngh_large_sampler(r: Random) -> tuple[int, int, int, float]:
    n = int(ILU(1, 10**15).sample(r))
    j = r.randint(1, n)
    return j, r.randint(j, n), n, r.uniform(-5, 5)


add(
    "normalized_gen_harmonic",
    "j k n a",
    r_normalized_gen_harmonic,
    D(
        sampler=ngh_sampler,
        label="n in {1, ..., 1000}, 1 <= j <= k <= n, a in [-5, 5]",
        pretty=f"{nobreak('n', IN, Int(1, 1000).pretty())}, 1 \u2264 j \u2264 k \u2264 n, "
        + nobreak("a", IN, U(-5, 5).pretty()),
        n=2000,
    ),
)
add(
    "normalized_gen_harmonic#large",
    "j k n a",
    r_normalized_gen_harmonic_large,
    D(
        sampler=ngh_large_sampler,
        label="n in {1, ..., 10^15} (log), 1 <= j <= k <= n, a in [-5, 5]",
        pretty=f"{nobreak('n', IN, ILU(1, 10**15).pretty())} (log), 1 \u2264 j \u2264 k \u2264 n, "
        + nobreak("a", IN, U(-5, 5).pretty()),
        n=2000,
        cpp=False,
    ),
    note="harmonic_large",
)

section("Lambert W and related functions")
add("lambertw", "x", r_lambertw, D(U(INV_E, 10)), D(LU(1e-300, 1e300)))
add(
    "lambertw_bp",
    "delta k",
    r_lambertw_bp,
    D(
        LU(1e-300, 1e300),
        Int(0, 0),
        label="delta in [1e-300, 1e300] (log), k = 0",
        pretty=f"{nobreak(GREEK['delta'], IN, LU(1e-300, 1e300).pretty())} (log), k = 0",
    ),
    D(
        LU(1e-300, math.nextafter(1 / math.e, 0.0)),
        Int(-1, -1),
        label="delta in [1e-300, 1/e) (log), k = -1",
        pretty=f"{nobreak(GREEK['delta'], IN, f'[{_u(1e-300)}, 1/e)')} (log), k = {MINUS}1",
    ),
    cpp=False,
    note="arb",
)
add("wrightomega", "x", r_wrightomega, D(U(-20, 20)), D(LU(1e-300, 1e300, 0)))
add(
    "wrightomega#c",
    "re im",
    c_wrightomega,
    CZ,
    D(LU(1e-300, 1e300, 0), LU(1e-300, 1e300, 0), n=5000),
    # near the branch cuts, Im z = +-pi with Re z <= -1
    D(
        sampler=lambda r: (
            r.uniform(-20, -1),
            r.choice((-1, 1)) * Offset(math.pi, LU(1e-16, 1e-3, 0)).sample(r),
        ),
        label="re in [-20, -1], im in +-(pi + +-[1e-16, 1e-3] (log))",
        pretty=f"{nobreak('Re z', IN, U(-20, -1).pretty())}, "
        + nobreak("Im z", IN, f"{PM}({_u(math.pi)} + {LU(1e-16, 1e-3, 0).pretty()})")
        + " (log)",
        n=2000,
    ),
    complex=True,
    note="omega_cut",
)
add("lambertw#c", "re im", _c(c_lambertw), CZ, complex=True)


lambertw_re = Offset(INV_E, LU(1e-16, 1e-4, 0))
lambertw_im = LU(1e-25, 1e-4, 0)
lambertw_tol = 1e-14
add(
    "lambertw#c_branch",
    "re im k tol",
    lambda re, im, k, tol: mp.lambertw(mp.mpc(re, im), int(k)),
    *(
        D(
            lambertw_re,
            lambertw_im,
            U(k, k),
            U(lambertw_tol, lambertw_tol),
            edges=tuple(
                (INV_E + 10.0**e, im, float(k), lambertw_tol)
                for e in range(-16, -3)
                for im in (0.0, -0.0)
            ),
            pretty=f"{nobreak('Re z', IN, lambertw_re.pretty())} (log), "
            f"{nobreak('Im z', IN, lambertw_im.pretty())} (log), "
            f"k = {_u(k)}, tol = {_u(lambertw_tol)}, incl. 26 real-axis points (Im z = {PM}0)",
            n=2000,
        )
        for k in (0, -1)
    ),
    D(
        LU(1e-300, 7.7e-5, -1),
        U(0, 0),
        U(-1, -1),
        U(lambertw_tol, lambertw_tol),
        pretty=f"{nobreak('Re z', IN, LU(1e-300, 7.7e-5, -1).pretty())} (log), "
        f"Im z = 0, k = {MINUS}1, tol = {_u(lambertw_tol)}",
        n=2000,
    ),
    complex=True,
)

section("Other special functions")
add("agm", "a b", r_agm, D(U(0, 10), U(0, 10)), D(LU(1e-300, 1e300), LU(1e-300, 1e300)))
BINOM_DOMAINS = (
    D(
        sampler=lambda r: (n := r.uniform(0, 100), r.uniform(0, n)),
        label="n in [0, 100], k in [0, n]",
        pretty=f"{nobreak('n', IN, '[0, 100]')}, {nobreak('k', IN, '[0, n]')}",
    ),
    D(
        sampler=lambda r: (n := r.randint(0, 1000), r.randint(0, n)),
        label="n in {0, ..., 1000}, k in {0, ..., n}",
        pretty=f"{nobreak('n', IN, f'{{0, {ELLIPSIS}, 1000}}')}, "
        + nobreak("k", IN, f"{{0, {ELLIPSIS}, n}}"),
    ),
)
add(
    "binom",
    "n k",
    r_binom,
    *BINOM_DOMAINS,
    D(LU(1e10, 1e15), U(0.5, 30), n=2000),
    D(U(-10, 10), LU(1e9, 1e12), n=2000),
)
add(
    "binomln",
    "n k",
    r_binomln,
    *BINOM_DOMAINS,
    D(
        sampler=lambda r: (n := LU(1e4, 1e308).sample(r), n * r.uniform(0.25, 0.5)),
        label="n in [1e4, 1e308] (log), k in [n/4, n/2]",
        pretty=f"{nobreak('n', IN, LU(1e4, 1e308).pretty())} (log), "
        + nobreak("k", IN, "[n/4, n/2]"),
        n=2000,
    ),
    D(LU(1e12, 1e300), Int(1, 32), n=2000),
    D(LU(1e50, 1e300), LU(1e-300, 0.5, 0), n=2000),
    D(
        sampler=lambda r: (n := LU(1e4, 1e15).sample(r), n - r.uniform(0.25, 8)),
        label="n in [1e4, 1e15] (log), n - k in [0.25, 8]",
        pretty=f"{nobreak('n', IN, LU(1e4, 1e15).pretty())} (log), "
        + nobreak("n − k", IN, "[0.25, 8]"),
        n=2000,
    ),
    D(
        sampler=lambda r: (-round(LU(1, 1e300).sample(r)), r.randint(1, 10000)),
        label="n in -round([1, 1e300]) (log), k in {1, ..., 10000}",
        pretty=f"{nobreak('n', IN, f'{MINUS}round({LU(1, 1e300).pretty()})')} (log), "
        + nobreak("k", IN, Int(1, 10000).pretty()),
        n=2000,
    ),
    D(U(-100, 100), U(-100, 100), n=2000),
    D(
        sampler=lambda r: (
            n := r.uniform(-32, 32),
            n + r.randint(1, 32) + LU(1e-15, 1e-3, 0).sample(r),
        ),
        label="n in [-32, 32], k = n + j + delta, j in {1, ..., 32}, "
        "delta in +-[1e-15, 1e-3] (log)",
        pretty=f"{nobreak('n', IN, U(-32, 32).pretty())}, k = n + j + δ, "
        f"{nobreak('j', IN, Int(1, 32).pretty())}, "
        f"{nobreak('δ', IN, LU(1e-15, 1e-3, 0).pretty())} (log)",
        n=2000,
    ),
    cpp=False,
)
add(
    "clausen",
    "n x",
    lambda n, x: _arb("clausen", n, x),
    *(D(U(n, n), U(-math.tau, math.tau), n=2000) for n in (1, 2, 3, 4, 5, 10, 20)),
    D(Int(1, 32), LU(1e2, 1e300, 0), n=2000),
    cpp=False,
    note="arb zeros_c",
)
add("diric", "n x", r_diric, D(Int(1, 20), U(-10, 10)), cpp=False, note="zeros_c")
add("sici.0", "x", r_si, D(U(-30, 30)), D(LU(1e-300, 1e300, 0)))
add("sici.1", "x", _osc_ci, D(U(-30, 30)), D(LU(1e-300, 1e300, 0)), note="zeros_c")
add("shichi.0", "x", r_shi, D(U(-30, 30)), D(LU(1e-300, 1e3, 0)))
add("shichi.1", "x", r_chi, D(U(-30, 30)), D(LU(1e-300, 1e3, 0)), note="zeros_c")
add(
    "polylog",
    "s x",
    lambda s, x: _arb("polylog", s, x),
    D(U(-20, 20), U(-10, 1)),
    D(U(-20, 20), LU(1e-300, 1e300, -1)),
    D(U(-20, 20), Offset(1, LU(1e-15, 1), -1)),
    D(Int(-20, 0), U(-2, 2)),
    D(
        sampler=lambda r: (
            r.randint(-19, 19) + LU(1e-14, 1e-3, 0).sample(r),
            Offset(-1, LU(1e-15, 0.1, 0)).sample(r),
        ),
        label="s = n + delta, n in {-19, ..., 19}, delta in +-[1e-14, 1e-3] (log), "
        "x = -1 + e, e in +-[1e-15, 0.1] (log)",
        pretty="s = n + δ, n ∈ {−19, …, 19}, δ ∈ ±[10⁻¹⁴, 10⁻³] (log), "
        "x = −1 + ε, ε ∈ ±[10⁻¹⁵, 0.1] (log)",
        n=5000,
    ),
    cpp=False,
    note="arb zeros_c",
)
add(
    "polylog#c",
    "s re im",
    lambda s, re, im: _acb(_arb_polylog_complex, s, re, im),
    D(U(-20, 20), U(-20, 20), U(-20, 20), n=5000),
    D(U(-20, 20), LU(1e-300, 1e300, 0), LU(1e-300, 1e300, 0), n=5000),
    D(U(-20, 20), Offset(1, LU(1e-15, 1e300)), U(0, 0), n=5000),
    D(U(-20, 20), Offset(1, LU(1e-15, 1e2)), LU(1e-20, 1e-2, 0), n=5000),
    cpp=False,
    complex=True,
    note="arb zeros_c",
)
add("spence", "x", r_spence, D(U(0, 2)), D(LU(1e-300, 1e300)))
# Arb, whose Ci, Chi, and Li2(1 - z) have the same branch cut as xsf, on (-inf, 0] (Si and Shi
# are entire); e^|Im z| (or e^|Re z|) overflows for |Im z| > 710
for f, (g, h), (re, im) in [
    ("sici", (flint.acb.si, flint.acb.ci), (1e300, 700)),
    ("shichi", (flint.acb.shi, flint.acb.chi), (700, 1e300)),
]:
    for i, r in enumerate([g, h]):
        add(
            f"{f}.{i}#c",
            "re im",
            lambda re, im, r=r: _acb(r, mp.mpc(re, im)),
            D(U(-30, 30), U(-30, 30), n=5000),
            D(LU(1e-300, re, 0), LU(1e-300, im, 0), n=5000),
            *((D(U(0, 0), U(-20, 20), n=2000),) if f == "sici" else ()),
            complex=True,
        )
add(
    "spence#c",
    "re im",
    lambda re, im: _acb(lambda z: (1 - z).polylog(2), mp.mpc(re, im)),
    D(U(-10, 10), U(-10, 10), n=5000),
    D(LU(1e-300, 1e300, 0), LU(1e-300, 1e300, 0), n=5000),
    complex=True,
)
add(
    "softplus",
    "x",
    r_softplus,
    D(U(-20, 20)),
    D(LU(1e-300, 1e300, 0)),
    cpp=False,
    f32_edges=NEG_EXP_TAIL_F32,
)
add(
    "log1mexp",
    "x",
    r_log1mexp,
    D(U(-20, 0)),
    D(LU(1e-300, 1e300, -1)),
    f32_edges=(*NEG_EXP_TAIL_F32, (-F32_TINY,)),
)
section("Convenience functions")
add("cbrt", "x", r_cbrt, D(LU(1e-300, 1e300, 0)), std=True)
add("exp10", "x", r_exp10, D(U(-1, 1)), D(U(-307, 308)))
add("exp2", "x", r_exp2, D(U(-1, 1)), D(U(-1022, 1023)), std=True)
add(
    "round",
    "x",
    lambda x: mp.nint(x),
    D(U(-10, 10)),
    # past 2^53, every f64 is an integer
    D(LU(1e-300, 1e16, 0)),
    # the ties, which round to even
    D(Offset(0.5, Each(-10, 9)), n=20),
)
add("radian", "d m s", r_radian, D(U(0, 360), U(0, 60), U(0, 60)))
for f, r in [
    ("sindg", r_sindg),
    ("cosdg", r_cosdg),
    ("tandg", r_tandg),
    ("cotdg", r_cotdg),
]:
    add(f, "x", r, D(U(-360, 360)), D(LU(1e-300, 1e14, 0)))
add("cospi", "x", r_cospi, D(U(-10, 10)), D(LU(1e-300, 1e15, 0)))
add("sinpi", "x", r_sinpi, D(U(-10, 10)), D(LU(1e-300, 1e15, 0)))
for f, r in [("cospi", mp.cospi), ("sinpi", mp.sinpi)]:
    add(
        f"{f}#c",
        "re im",
        _c(r),
        CZ,
        D(LU(1e-300, 1e15, 0), LU(1e-300, 100, 0), n=5000),
        complex=True,
        note="zeros_c",
    )
add(
    "log1p",
    "x",
    r_log1p,
    D(U(-1, 1)),
    D(LU(1e-300, 1e300)),
    D(LU(1e-300, 1, -1)),
    std=True,
)
add("log1pmx", "x", r_log1pmx, D(U(-1, 2)), D(LU(1e-300, 1, 0)), D(LU(1, 1e300)))
add("expm1", "x", r_expm1, D(U(-2, 2)), D(LU(1e-300, 709, 0)), std=True)
for f, r in [("log1p", mp.log1p), ("expm1", mp.expm1)]:
    add(
        f"{f}#c",
        "re im",
        _c(r),
        CZ,
        D(LU(1e-300, 1, 0), LU(1e-300, 1, 0), n=5000),
        complex=True,
    )
add(
    "cosm1",
    "x",
    r_cosm1,
    D(U(-math.pi, math.pi)),
    D(LU(1e-300, 1e3, 0)),
    D(
        sampler=lambda r: (
            r.choice((-1, 1))
            * math.nextafter(
                math.tau * Int(1, 32).sample(r),
                r.choice((-math.inf, math.inf)),
                steps=r.randint(0, 127),  # allow for rounding in the center
            ),
        ),
        label="k in {1, ..., 32}, x within 128 ulps of +-2 pi k",
        pretty=f"{nobreak('k', IN, Int(1, 32).pretty())}, "
        + nobreak("x", f"within 128 ulps of {PM}{_u(math.tau)}k"),
    ),
    note="zeros_c",
)
add(
    "powm1",
    "x y",
    r_powm1,
    D(LU(1e-3, 1e3), U(-5, 5)),
    D(Offset(1, LU(1e-15, 0.1, 0)), LU(1e-3, 1e3, 0)),
    D(LU(1e-300, 1e300), LU(1e-300, 1e-3, 0)),
    D(U(-10, 0), Int(-50, 50)),
    cpp=False,
)
add(
    "xlogy",
    "x y",
    r_xlogy,
    D(LU(1e-300, 1e300, 0), LU(1e-300, 1e300)),
    D(U(-10, 10), Offset(1, LU(1e-16, 1e-3, 0))),
)
add(
    "xlog1py",
    "x y",
    r_xlog1py,
    D(LU(1e-300, 1e300, 0), LU(1e-300, 1e300)),
    D(U(-10, 10), U(-1, 1)),
)
add(
    "xlogy#c",
    "xr xi yr yi",
    c_xlogy,
    D(U(-10, 10), U(-10, 10), U(-10, 10), U(-10, 10), n=5000),
    D(
        U(-10, 10),
        U(-10, 10),
        Offset(1, LU(1e-16, 1e-3, 0)),
        LU(1e-16, 1e-3, 0),
        n=5000,
    ),
    complex=True,
)
add(
    "xlog1py#c",
    "xr xi yr yi",
    c_xlog1py,
    D(U(-10, 10), U(-10, 10), U(-10, 10), U(-10, 10), n=5000),
    D(U(-10, 10), U(-10, 10), LU(1e-300, 1, 0), LU(1e-300, 1, 0), n=5000),
    complex=True,
)
for f, r in [("logaddexp", r_logaddexp), ("logaddexp2", r_logaddexp2)]:
    add(
        f,
        "x y",
        r,
        D(U(-100, 100), U(-100, 100)),
        D(LU(1e-300, 1e300, 0), LU(1e-300, 1e300, 0)),
        cpp=False,
        note="zeros_c",
        f32_edges=((-F32_MAX, F32_MAX), (-F32_MAX, -F32_MAX)),
    )
add(
    "exprel",
    "x",
    r_exprel,
    D(U(-2, 2)),
    D(LU(1e-300, 709, 0)),
    f32_edges=((88.0,), (89.0,), (93.0,), (94.0,)),
)
add(
    "sinc",
    "x",
    r_sinc,
    D(U(-10, 10)),
    D(LU(1e-300, 1e15, 0)),
    cpp=False,
    note="zeros_c",
)

section("Functions of arrays")


def elements(r: Random, dist: Dist, n: int, inf: tuple[float, ...]) -> list[float]:
    """`n` samples of `dist`, each replaced by one of `inf` with probability 1/4, but with at
    least one finite."""
    xs = [
        r.choice(inf) if inf and r.random() < 0.25 else dist.sample(r) for _ in range(n)
    ]
    if not any(map(math.isfinite, xs)):
        xs[r.randrange(n)] = dist.sample(r)
    return xs


def xs_domain(dist: Dist, inf: tuple[float, ...] = (), index: bool = False) -> Domain:
    """An array x of n in {1, ..., 20} elements (see `elements`), preceded by a random index j
    into it if `index`."""

    def sampler(r: Random) -> list[float]:
        n = r.randint(1, 20)
        xs = elements(r, dist, n, inf)
        return [r.randrange(n), *xs] if index else xs

    sign, pretty = ("+-", PM) if math.inf in inf else ("-", MINUS)
    return D(
        sampler=sampler,
        label=f"x in {dist.desc()}^n"
        + (f" or {sign}inf (1/4)" if inf else "")
        + ", n in {1, ..., 20}"
        + (", j in {0, ..., n - 1}" if index else ""),
        pretty=f"{array('x', dist, f'{pretty}\u221e' if inf else '')}, "
        + nobreak("n", IN, Int(1, 20).pretty())
        + (f", {nobreak('j', IN, f'{{0, {ELLIPSIS}, n {MINUS} 1}}')}" if index else ""),
    )


INFS: Final = (-math.inf, math.inf)
add(
    "logsumexp",
    "x",
    r_logsumexp,
    xs_domain(U(-50, 50)),
    xs_domain(LU(1e-300, 1e300, 0)),
    xs_domain(U(-50, 50), INFS),
    cpp=False,
    note="arr",
)
for f, r in [("softmax", r_softmax), ("log_softmax", r_log_softmax)]:
    add(
        f,
        "j x",
        r,
        xs_domain(U(-50, 50), index=True),
        xs_domain(LU(1e-300, 1e300, 0), index=True),
        xs_domain(U(-50, 50), INFS[:1], index=True),
        cpp=False,
        note="arr elem",
    )


def poly_domain(z: Dist, c: Dist) -> Domain:
    """z, and the coefficients c of a polynomial of degree n in {0, ..., 20}."""
    return D(
        sampler=lambda r: (
            z.sample(r),
            z.sample(r),
            *(c.sample(r) for _ in range(r.randint(0, 20) + 1)),
        ),
        label=f"re, im in {z.desc()}, c in {c.desc()}^(n + 1), n in {{0, ..., 20}}",
        pretty=f"{nobreak(GREEK['re'] + ', ' + GREEK['im'], IN, z.pretty())}"
        + (" (log)" if _is_log(z) else "")
        + f", {array('c', c, length='\u207f\u207a\u00b9')}, "
        + nobreak("n", IN, Int(0, 20).pretty()),
    )


add(
    "cevalpoly",
    "re im c",
    c_cevalpoly,
    poly_domain(U(-2, 2), U(-1, 1)),
    poly_domain(LU(1e-3, 1e3, 0), LU(1e-3, 1e3, 0)),
    complex=True,
    note="zeros_c",
)


NOTES: dict[str, str] = {
    "ks2_int": (
        "The reference uses exact integer path counts. "
        "For unequal samples, exact counting is limited by the work needed for the rank "
        "or diagonal recurrence. The diagonal cutoff depends on the sample sizes and threshold."
    ),
    "kt_int": "The reference uses exact integer counts divided by the factorial.",
    "kt_arb": "Arb reference from Fourier inversion of the lattice characteristic function. SciPy uses a normal approximation.",
    "ansari": "The SciPy comparison uses the exact distribution when both samples have fewer than 55 observations and a normal approximation with continuity correction otherwise.",
    "mwu_int": (
        "The reference uses exact integer counts divided by the binomial coefficient. "
        "Large samples use an approximation; with sample sizes through 200, the sampled peak "
        "relative error within two standard deviations of the mean was about 1.3e-6."
    ),
    "arb": "Arb reference.",
    "arb_abs": "Arb reference. Uses absolute error when the reference magnitude is below 1.",
    "ellipcel": (
        r"Arb reference. For $`f = aF_a + bF_b`$, the error scale is "
        r"$`A = |aF_a| + |bF_b|`$. The integrals $`F_a`$ and $`F_b`$ each have one coefficient "
        r"set to one and the other to zero."
    ),
    "zeros_c": "Ill-conditioned near the zeros.",
    "componentwise": "The error is the larger of the errors of the real and imaginary parts.",
    "zeros": "Ill-conditioned near the zeros, where the largest errors are.",
    "harmonic_large": "Arb reference. The C++ loop can take linear time in the sampled range.",
    "osc": (
        r"For $`\lvert x\rvert > \lvert v\rvert`$: "
        r"$`A = \sqrt{J_v(\lvert x\rvert)^2 + Y_v(\lvert x\rvert)^2}`$."
    ),
    "neg": (
        r"Ill-conditioned for negative non-integer $`a`$ with large $`\lvert a\rvert`$, and near the "
        r"poles of $`\Gamma(a + b)`$ (or $`\Gamma(a + m)`$), where the largest errors are."
    ),
    "osc_hyp0f1": (
        r"For $`z < 0`$ with $`x = 2\sqrt{-z} > \lvert b - 1\rvert`$: "
        r"$`A = \lvert\Gamma(b)\rvert (x/2)^{1-b} \sqrt{J_{b-1}(x)^2 + Y_{b-1}(x)^2}`$."
    ),
    "beta_dist": r"$`\mu = a / (a + b)`$, $`\sigma^2 = \mu(1 - \mu) / (a + b + 1)`$.",
    "ncx2": r"$`\mu = v + \mathrm{nc}`$, $`\sigma^2 = 2(v + 2\,\mathrm{nc})`$.",
    "root": (
        r"Reference: the root of $`F(x) = p`$, with $`F`$ the forward reference, which must be the "
        r"only sign change on a log-uniform grid of 225 points in $`[10^{-100}, 10^{12}]`$; the "
        "inputs with more than one are left out."
    ),
    "seq": r"The element of order $`v`$ (or $`n`$) of the sequence.",
    "none": (
        "inf (k) counts the `None` results, where it cannot compute the result to a relative "
        "error of about $`10^{-13}`$."
    ),
    "lq_unit": (
        r"In the rows near $`\lvert z\rvert = 1`$, the xsf-rust peaks are in "
        r"$`1 \lt \lvert z\rvert \lt 1.0001`$, where type 3 uses the forward recurrence, and the "
        r"xsf $`\infty`$ are in $`\lvert z\rvert \ge 1.0001`$ "
        "([#1654](https://github.com/jorenham/xsf-rust/issues/1654))."
    ),
    "omega_cut": (
        r"In the near-cut row, the peak is where $`\mathrm{Im}\,z`$ is the f64 nearest to "
        r"$`-\pi`$: both return the value across the lower cut "
        "([#1658](https://github.com/jorenham/xsf-rust/issues/1658))."
    ),
    "nan": (
        "inf (k) counts the NaN results, where its error estimate says that none of its digits "
        "are correct."
    ),
}

NOTES |= {
    "inv": (
        "Reference: the mpmath root of the forward reference. Ill-conditioned where the forward "
        "function is flat, e.g. in its tails."
    ),
    "sph_arb": "Arb reference for n > 100.",
    "osc_sph": (
        r"For $`x > n + 1/2`$: "
        r"$`A = \sqrt{\pi/(2x)}\,\sqrt{J_{n+1/2}(x)^2 + Y_{n+1/2}(x)^2}`$."
    ),
    "osc_c": r"$`A = \sqrt{\lvert J_v(z)\rvert^2 + \lvert Y_v(z)\rvert^2}`$.",
    "osc_coulomb": (
        r"For $`\rho > \eta + \sqrt{\eta^2 + l(l+1)}`$: "
        r"$`A = \sqrt{F_l(\eta,\rho)^2 + G_l(\eta,\rho)^2}`$."
    ),
    "osc_coulomb_prime": (
        r"For $`\rho > \eta + \sqrt{\eta^2 + l(l+1)}`$: "
        r"$`A = \sqrt{F_l'(\eta,\rho)^2 + G_l'(\eta,\rho)^2}`$."
    ),
    "osc_sph_c": (
        r"For $`\lvert z\rvert > n + 1/2`$: "
        r"$`A = \sqrt{\pi/(2\lvert z\rvert)}\,"
        r"\sqrt{\lvert J_{n+1/2}(z)\rvert^2 + \lvert Y_{n+1/2}(z)\rvert^2}`$."
    ),
    "osc_cz": (
        r"For $`\lvert z\rvert > \lvert v\rvert`$: "
        r"$`A = s\sqrt{\lvert J_v(z)\rvert^2 + \lvert Y_v(z)\rvert^2}`$, with "
        r"$`s = e^{-\lvert\mathrm{Im}\,z\rvert}`$ for `bessel_je` and `bessel_ye`, else 1."
    ),
    "bessel_seq_osc": (
        r"For $`\lvert z\rvert > v+i`$, use the Bessel modulus at order $`v+i`$, "
        "including the exponential scaling for the scaled functions."
    ),
    "osc_hyp0f1_c": (
        r"For $`4\lvert z\rvert > (b - 1)^2`$, with $`x = 2\sqrt{-z}`$: "
        r"$`A = \lvert\Gamma(b)\rvert \lvert x/2\rvert^{1-b} "
        r"\sqrt{\lvert J_{b-1}(x)\rvert^2 + \lvert Y_{b-1}(x)\rvert^2}`$."
    ),
    "kelvin": (
        r"$`A`$ = the modulus of the complex function, "
        r"e.g. $`\lvert\mathrm{ber}\,x + i\,\mathrm{bei}\,x\rvert`$ for `ber` and `bei`."
    ),
    "airy": (
        r"For $`x < 0`$: $`A = \sqrt{\mathrm{Ai}(x)^2 + \mathrm{Bi}(x)^2}`$, "
        r"or $`\sqrt{\mathrm{Ai}'(x)^2 + \mathrm{Bi}'(x)^2}`$ for the derivatives."
    ),
    "binom_dist": r"$`\sigma^2 = np(1 - p)`$.",
    "cvm_rank": (
        "The finite-sample reference counts pooled rank orders with integer polynomials. "
        "Moderate sample pairs are (2, 200), (4, 200), (16, 19), (20, 20), (25, 26), and (32, 32). "
        "The SciPy comparison uses the exact distribution for the small and moderate sizes "
        "and the asymptotic approximation for the remaining sizes."
    ),
    "cvm_large": (
        "The large-sample reference inverts the moment generating function of the statistic, a "
        "power of the transfer operator for one pooled rank, in 128-bit arithmetic. SciPy uses "
        "its asymptotic approximation."
    ),
    "cvm": (
        "Reference: the approximation for finite $`n`$ that it computes, eq. 1.8 of Cs\u00f6rg\u0151 and "
        "Faraway (1996), so this is the error of its evaluation, not of the approximation."
    ),
    "tqmc": "SciPy uses randomized quasi-Monte Carlo integration with a fixed seed.",
    "tvn": "With `epsi` = $`10^{-14}`$, its lower bound.",
    "mvn": (
        r"Unit variances, common correlation $`\rho`$, and equal upper limits $`h`$. "
        "The reference conditions on the common normal factor."
    ),
    "mvt_ar1": (
        r"AR(1) correlation $`\rho^{|i-j|}`$. The first and last intervals are "
        r"$`(-\infty,h]`$ and $`[-h,\infty)`$, with $`[h-1,h+1]`$ between them. "
        "Conditional Gaussian density propagation and chi quadrature give an estimated "
        "relative reference error below 3e-11."
    ),
    "srange": "The reference averages the chi tail over the density of the normal range in Arb.",
    "stable": (
        "The reference is a trapezoidal sum in Arb for the integral of the characteristic function."
    ),
    "tw": (
        "The reference is a Gauss-Legendre discretization in Arb of the Fredholm determinants of "
        "the Airy kernel."
    ),
    "mvt": (
        r"Unit diagonal, common correlation $`\rho`$, and equal upper limits $`h`$. "
        "The reference integrates over the common normal factor shifted by a chi variate."
    ),
    "abs": (
        r"Absolute error $`\sim 10^{-16}`$ at best, so the relative error is large for tiny "
        "probabilities."
    ),
    "sf": (
        "C++ xsf subtracts the CDF from one, so the relative error is large for tiny "
        "probabilities."
    ),
    "all": (
        "The last element: degree $`n`$ (and order $`m`$) of the output up to degree $`n`$ (and "
        r"order $`\lvert m\rvert`$)."
    ),
    "riccati": (
        r"Order $`n`$ of the output for the orders $`0, \ldots, 100`$ (`N = 101`). For "
        r"$`x > n + 1/2`$: "
        r"$`A = \sqrt{\pi x/2}\,\sqrt{J_{n+1/2}(x)^2 + Y_{n+1/2}(x)^2}`$."
    ),
    "lmbda": (
        r"The last order, $`v`$. For $`x > u`$, with $`u = v`$, or $`v + 1`$ for the derivative: "
        r"$`A = \Gamma(v + 1) (2/x)^v \sqrt{J_u(x)^2 + Y_u(x)^2}`$."
    ),
    "arr": (
        r"In the rows with $`\infty`$, each element is $`\pm\infty`$ with probability 1/4 (but "
        r"at least one is finite), or only $`-\infty`$ for `softmax` and `log_softmax`, which can "
        r"be NaN for $`+\infty`$, like in SciPy."
    ),
    "elem": r"Element $`j`$ or $`k`$ of the output.",
    "lame": (
        r"For $`s < k`$: $`A = \max\lvert E^p_n\rvert`$ over 129 points of $`[0, h]`$ or "
        r"$`[h, k]`$, whichever has $`s`$."
    ),
    "zeros_n": (
        r"Element $`k`$ of the outputs for `N = 500` (counting from 1): the zero $`k`$, or the "
        "value there."
    ),
    "u64": (
        r"Results above $`2^{53}`$ are compared after rounding to f64, so an off-by-one there "
        r"is not visible."
    ),
    "zeros_k": r"The last element: zero $`k`$ of the first $`k`$ (`nt = k`).",
    "jnjnp": (
        r"Element $`k`$ of the outputs for `N` zeros: the zero $`x_k`$, its order $`n_k`$, its "
        r"serial number $`m_k`$, and whether it is a zero of $`J_{n_k}'`$ (1) or $`J_{n_k}`$ (0). "
        r"The zeros of $`J_1`$ and $`J_0' = -J_1`$ come in either order, by rounding; they are "
        r"compared as if $`J_1`$ is first."
    ),
    "y_zeros": (
        r"The real zeros (`complex = false`), or the complex ones with "
        r"$`\mathrm{Im}\, z > 0`$ (`complex = true`)."
    ),
    "gauss": (
        r"Node (`.0`) or weight (`.1`) $`k`$ of the $`n`$-point rule, with the nodes in ascending "
        "order."
    ),
    "numbers": r"Element $`n`$ of the output for `N = 500` (counting from 0).",
    "poly": (
        r"Rows with $`n \in \{\ldots\}`$ use an integer degree (`i32`, or `u32` for Hermite), "
        "the others an `f64` degree."
    ),
    "poly_c": r"Complex $`z`$ has an `f64` degree, also in the rows with $`n \in \{\ldots\}`$.",
    "zernike": "Absolute error with $`A = 1`$.",
    "mathieu": (
        "Reference of this section: the eigenvalues and eigenvectors of the recurrence relations "
        "[DLMF 28.4.5-8](https://dlmf.nist.gov/28.4#ii), the Fourier series "
        "[28.4.1-4](https://dlmf.nist.gov/28.4#i), and the series of Bessel function products "
        "[28.24.2-5](https://dlmf.nist.gov/28.24), in mpmath."
    ),
    "mathieu_cv": (
        "In xsf, for some $`m`$ and $`q`$, the result is the characteristic value of another "
        "order of the same parity, which the other functions of this section then use, and for "
        r"$`m = 0`$ and $`\lvert q\rvert \lesssim 10^{-162}`$ it is NaN."
    ),
    "mathieu_osc": (
        r"$`A = \sqrt{y^2 + y'^2 / w}`$ for $`y = \mathrm{ce}_m`$ or $`\mathrm{se}_m`$, and "
        r"$`\sqrt{w y^2 + y'^2}`$ for $`y'`$, with "
        r"$`w = \max(\lvert a - 2 q \cos 2x\rvert, 1)`$ and $`a`$ the characteristic value."
    ),
    "mathieu_mod": (
        r"For $`2 q \cosh 2x > a`$, with $`a`$ the characteristic value: "
        r"$`A = \sqrt{M^{(1)}(x)^2 + M^{(2)}(x)^2}`$ for the first and second kind $`M^{(j)}`$ "
        r"(or their derivatives)."
    ),
    "mathieu_coef": r"Coefficient $`k`$ of the output.",
    "sw_seq": r"Mode $`n`$ of the output for the modes $`m, \ldots, 20`$.",
    "sw_cv": "With the characteristic value `cv` rounded to the nearest f64.",
    "sw_ang": (
        r"For $`q = \lambda \mp c^2 x^2 - m^2 / (1 - x^2) > 0`$ (prolate: $`-`$, oblate: $`+`$), "
        r"with the characteristic value $`\lambda`$: "
        r"$`A = \sqrt{S^2 + (1 - x^2) S'^2 / \hat q}`$ for the angular function $`S`$, and "
        r"$`\sqrt{\hat q / (1 - x^2)}\,A`$ for $`S'`$, with "
        r"$`\hat q = \max(q, ((1 - x^2) q'^2)^{1/3})`$."
    ),
    "sw_rad": (
        r"For $`c^2 x^2 > \lambda \pm m^2 / (x^2 \mp 1)`$ (prolate: upper signs, oblate: lower): "
        r"$`A = \sqrt{R_1^2 + R_2^2}`$ for the radial functions of the first and second kind "
        r"$`R_1`$ and $`R_2`$, and $`\sqrt{R_1'^2 + R_2'^2}`$ for their derivatives."
    ),
}

NOT_COVERED = """\
## Not covered

- Other: `lanczos_sum_expg_scaled` (internal) and the `extended_*_error` metrics
"""

BY_NAME: Final = {s.name: s for s in SPECS}


def _arb_eval_euler(n: flint.arb, x: flint.arb) -> flint.arb:
    # https://dlmf.nist.gov/24.4.E22
    m = _arb_int(n) + 1
    return 2 * (x.bernoulli_poly(m) - (1 << m) * (x / 2).bernoulli_poly(m)) / m


def _arb_clausen(n: flint.arb, x: flint.arb) -> flint.arb:
    order = _arb_int(n)
    y = flint.acb(0, x).exp().polylog(order)
    return y.real if order % 2 else y.imag


def _arb_dirichlet_l5(s: flint.arb | flint.acb, k: flint.arb | flint.acb) -> flint.acb:
    return flint.dirichlet_char(5, 2).l(flint.acb(s))


def _arb_dedekind_zeta(s: flint.acb, d: flint.acb) -> flint.acb:
    # For D = -4 and 5 the quadratic character has Conrey number -1 mod |D|.
    q = abs(_arb_int(d.real))
    return s.zeta() * flint.dirichlet_char(q, q - 1).l(s)


def _arb_epstein_zeta(
    s: flint.arb, a: flint.arb, b: flint.arb, c: flint.arb
) -> flint.arb:
    """The Chowla-Selberg formula, for abs(b) <= min(a, c) and s not in {0, 1/2, 1}."""
    if c < a:
        a, c = c, a
    v = s - 0.5
    y = (4 * a * c - b * b).sqrt() / (2 * a)
    x = 2 * flint.arb.pi() * y
    # The terms are at most n^p K_v(n x), and K_v(t + x) <= exp(-x) K_v(t).
    p = abs(v) + 1
    count = 20 + flint.ctx.prec // 4
    first = (count + 1) ** p * (x * (count + 1)).bessel_k(v)
    tail = first / (1 - (p / (count + 1) - x).exp())
    total = flint.arb(0, tail.upper())
    for n in range(1, count + 1):
        divisors = sum(flint.arb(d) ** (-2 * v) for d in range(1, n + 1) if n % d == 0)
        angle = (n * b / a).cos_pi()
        total += flint.arb(n) ** v * divisors * (x * n).bessel_k(v) * angle
    pi_s = flint.arb.pi() ** s
    # The functional equation of zeta removes the poles of gamma(s - 1/2) at s < 0.
    mean = pi_s**2 / flint.arb.pi() * (1 - s).gamma() * (2 - 2 * s).zeta()
    if s > 0.75:
        mean = flint.arb.pi().sqrt() * v.gamma() * (2 * v).zeta()
    fourier = 4 * pi_s * y**-v * total
    return 2 * a**-s * ((2 * s).zeta() + (mean * y ** (-2 * v) + fourier) * s.rgamma())


def _arb_polylog_complex(s: flint.acb, re: flint.acb, im: flint.acb) -> flint.acb:
    z = flint.acb(re.real, im.real)
    y = z.polylog(s)
    # Arb takes the lower lip for exactly real inputs on the cut.
    return y.conjugate() if z.imag.is_zero() and z.real > 1 else y


@overload
def arb_hyp1f1(a: flint.arb, b: flint.arb, z: flint.arb) -> flint.arb: ...
@overload
def arb_hyp1f1(a: flint.arb, b: flint.arb, z: flint.acb) -> flint.acb: ...
def arb_hyp1f1(
    a: flint.arb, b: flint.arb, z: flint.arb | flint.acb
) -> flint.arb | flint.acb:
    """Arb's 1F1, but the terminating sum at integers b <= a <= 0, where Arb does not stop at
    the pole of b. Longer sums fall through to Arb."""
    if not (
        a.is_integer() and b.is_integer() and -1000 <= b <= a <= 0 and z.is_finite()
    ):
        return z.hypgeom_1f1(a, b)
    s = t = z**0
    for k in range(-_arb_int(a)):
        t = t * (a + k) * z / ((b + k) * (k + 1))
        s += t
    return s


def _arb_coulomb(l: flint.arb, eta: flint.arb, rho: flint.arb, i: int) -> flint.arb:
    """F, G, F' or G' for i = 0, 1, 2, 3, with u' = S u_l - R u_(l+1) (DLMF 33.4.4)."""
    u = rho.coulomb(l, eta)
    if i < 2:
        return u[i]
    k = l + 1
    s = k / rho + eta / k
    r = (1 + (eta / k) ** 2).sqrt()
    return s * u[i - 2] - r * rho.coulomb(k, eta)[i - 2]


# the same functions in Arb (python-flint), on balls, to check the references (`--arb-check`)
ARB: Final[dict[str, _ArbFn[flint.arb | flint.acb]]] = {
    "kolmogn1": _arb_kolmogn,
    "kolmogn1c": lambda n, x: _arb_kolmogn(n, x, sf=True),
    "tracy_widom_cdf": lambda beta, x: _arb_tracy_widom(0, beta, x),
    "tracy_widom_sf": lambda beta, x: _arb_tracy_widom(1, beta, x),
    "tracy_widom_pdf": lambda beta, x: _arb_tracy_widom(2, beta, x),
    "geninvgauss_cdf": lambda x, p, b: _arb_geninvgauss_sf(1 / x, -p, b),
    "geninvgauss_sf": _arb_geninvgauss_sf,
    "genhyperbolic_cdf": lambda x, p, a, b: _arb_genhyperbolic_sf(-x, p, a, -b),
    "genhyperbolic_sf": _arb_genhyperbolic_sf,
    "levy_stable_pdf": lambda x, a, b: _arb_levy_stable(0, x, a, b),
    "levy_stable_cdf": lambda x, a, b: _arb_levy_stable(1, x, a, b),
    "levy_stable_sf": lambda x, a, b: _arb_levy_stable(2, x, a, b),
    "pearson_cdf": lambda x, g, k: _arb_pearson(0, x, g, k),
    "pearson_sf": lambda x, g, k: _arb_pearson(1, x, g, k),
    "pearson_pdf": lambda x, g, k: _arb_pearson(2, x, g, k).exp(),
    "pearson_logpdf": lambda x, g, k: _arb_pearson(2, x, g, k),
    "pearson4_cdf": _arb_pearson4_cdf,
    "pearson4_sf": lambda x, m, nu: _arb_pearson4_cdf(-x, m, -nu),
    "pearson4_pdf": lambda x, m, nu: _arb_pearson4_logpdf(x, m, nu).exp(),
    "pearson4_logpdf": _arb_pearson4_logpdf,
    "log_betainc": _arb_log_betainc,
    "log_betaincc": lambda a, b, x: _arb_log_betainc(a, b, x, upper=True),
    "expn#real": lambda nu, x: x.expint(nu),
    "scaled_expn": lambda nu, x: x * x.exp() * x.expint(nu),
    "logint": lambda x: x.li(),
    "offset_logint": lambda x: x.li(offset=True),
    "riemann_r": _arb_riemann_r,
    "riemann_siegel_theta": _arb_riemann_siegel_theta,
    "riemann_siegel_z": lambda t: (
        (
            (_arb_riemann_siegel_theta(t) * flint.acb(0, 1)).exp()
            * flint.acb(0.5, t).zeta()
        ).real
    ),
    "fermi_dirac_integral": lambda j, x: -(-x.exp()).polylog(j + 1),
    "clausen": _arb_clausen,
    "bose_einstein_integral": lambda j, x: flint.acb(x.exp()).polylog(j + 1).real,
    "eval_bernoulli": lambda n, x: x.bernoulli_poly(_arb_int(n)),
    "eval_euler": _arb_eval_euler,
    "polylog": lambda s, x: x.polylog(s),
    "binomln": _arb_binomln,
    "multibetaln": _arb_multibetaln,
    "pow_rising_ln": _arb_pow_rising_ln,
    "pow_falling_ln": _arb_pow_falling_ln,
    "eval_zernike_radial": _arb_zernike_radial,
    "gamma": lambda x: x.gamma(),
    "barnes_g": lambda x: flint.acb(x).barnes_g().real,
    "log_barnes_g": lambda x: flint.acb(x).log_barnes_g().real,
    "rgamma": lambda x: x.rgamma(),
    "digamma": lambda x: x.digamma(),
    "ln_sub_digamma": _arb_ln_sub_digamma,
    "polygamma": lambda n, x: flint.acb(x).polygamma(n),
    "erfinv": lambda y: y.erfinv(),
    "erfcinv": lambda y: y.erfcinv(),
    "bessel_j0": lambda x: x.bessel_j(0),
    "bessel_j1": lambda x: x.bessel_j(1),
    "bessel_y0": lambda x: x.bessel_y(0),
    "bessel_y1": lambda x: x.bessel_y(1),
    "bessel_i0": lambda x: x.bessel_i(0),
    "bessel_i1": lambda x: x.bessel_i(1),
    "bessel_k0": lambda x: x.bessel_k(0),
    "bessel_k1": lambda x: x.bessel_k(1),
    "bessel_j": lambda v, x: x.bessel_j(v),
    "bessel_y": lambda v, x: x.bessel_y(v),
    "bessel_i": lambda v, x: x.bessel_i(v),
    "bessel_i_ln": _arb_bessel_i_ln,
    "bessel_k": lambda v, x: x.bessel_k(v),
    "bessel_k_dv": _arb_bessel_k_dv,
    "gammainc_da": _arb_gammainc_da,
    "betainc_da": lambda a, b, x: _arb_betainc_dab(a, b, x, False),
    "betainc_db": lambda a, b, x: _arb_betainc_dab(a, b, x, True),
    "bessel_k_ln": lambda v, x: (
        x.bessel_k(v).log() if x < 1e6 else x.bessel_k(v, scaled=True).log() - x
    ),
    "zeta": lambda x, q: x.zeta(q),
    "riemann_zeta": lambda x: x.zeta(),
    "dirichlet_eta": lambda s: flint.acb(s).dirichlet_eta().real,
    "dirichlet_beta": lambda s: flint.dirichlet_char(4, 3).l(flint.acb(s)).real,
    "mittag_leffler": _mittag_leffler,
    "dirichlet_l": lambda s, k: flint.dirichlet_char(3, 2).l(flint.acb(s)).real,
    "dirichlet_l#c": _arb_dirichlet_l5,
    "dedekind_zeta": lambda s, d: _arb_dedekind_zeta(flint.acb(s), flint.acb(d)).real,
    "epstein_zeta": _arb_epstein_zeta,
    "lerch_phi": lambda z, s, a: flint.acb(z).lerch_phi(s, a).real,
    "elliprc": flint.acb.elliptic_rc,
    "elliprd": flint.acb.elliptic_rd,
    "elliprf": flint.acb.elliptic_rf,
    "elliprg": flint.acb.elliptic_rg,
    "elliprj": flint.acb.elliptic_rj,
    "lauricella_fd": _arb_lauricella_fd,
    "hyp0f1": lambda b, z: z.hypgeom_0f1(b),
    "hyp1f1": arb_hyp1f1,
    "hypu": lambda a, b, x: x.hypgeom_u(a, b),
    "whittaker_m": _arb_whittaker_m,
    "whittaker_w": _arb_whittaker_w,
    "coulomb_f": lambda l, eta, rho: _arb_coulomb(l, eta, rho, 0),
    "coulomb_g": lambda l, eta, rho: _arb_coulomb(l, eta, rho, 1),
    "coulomb_f_prime": lambda l, eta, rho: _arb_coulomb(l, eta, rho, 2),
    "coulomb_g_prime": lambda l, eta, rho: _arb_coulomb(l, eta, rho, 3),
    "hyp2f1": lambda a, b, c, x: x.hypgeom_2f1(a, b, c),
    "hyp3f2": lambda a1, a2, a3, b1, b2, z: z.hypgeom([a1, a2, a3], [b1, b2]),
    "hyp2f2": lambda a1, a2, b1, b2, z: z.hypgeom([a1, a2], [b1, b2]),
    "hyp1f2": lambda a, b1, b2, z: z.hypgeom([a], [b1, b2]),
    "hyp0f2": lambda b1, b2, z: z.hypgeom([], [b1, b2]),
    # the Borel sum of the divergent series, for z < 0 (DLMF 13.6.21)
    "hyp2f0": lambda a1, a2, z: (-1 / z) ** a1 * (-1 / z).hypgeom_u(a1, a1 - a2 + 1),
    **{
        # pyrefly: ignore [bad-index, implicit-any-lambda]  # pyrefly bug: keyword-only lambda defaults
        f"hyppfq#{p}f{q}": lambda *v, p=p: v[-1].hypgeom(list(v[:p]), list(v[p:-1]))
        for p, q in [(3, 3), (2, 3), (1, 3), (0, 3)]
    },
}

# the loop variables of the registrations above
del i, f, dom, scaled, r, names, v, x_hi, note, domains, kind, family, hi, rp, g, ref
del b, re, im, d, name, center, sf, log, degree, args, params, p, call, zmax, seq, odd
del kd, j, modulus, reference, h, other
