"""SciPy (or NumPy) versions of the functions that xsf lacks, for the second column of the table.

Each is called on the same inputs and in the same precision as xsf-rust. Only
where SciPy has the same function, with the same definition and argument convention; so not:

| xsf-rust                     | SciPy                                        |
| ---------------------------- | -------------------------------------------- |
| `eval_hermite_h(e)`, f64 `n` | integer `n` only                             |
| `eval_sh_jacobi`             | the generalized Gegenbauer polynomial        |
| `mathieu_ce`, `mathieu_se`   | `mathieu_cem` and `mathieu_sem` take degrees |
| `perm`                       | 0 for `k > n`, not the falling factorial     |
"""

import math
import warnings
from collections.abc import Callable, Collection, Sequence
from dataclasses import dataclass
from functools import partial
from typing import Final

import numpy as np
import numpy.typing as npt
import scipy
import scipy.special as sp
import scipy.stats as st
import specs
from scipy._lib._array_api import array_namespace
from scipy.stats._hypotests import (
    _pval_cvm_2samp_asymptotic,  # pyrefly: ignore [missing-module-attribute]
    _pval_cvm_2samp_exact,  # pyrefly: ignore [missing-module-attribute]
)
from scipy.stats._mannwhitneyu import _MWU  # pyrefly: ignore [missing-module-attribute]
from scipy.stats._morestats import _ABW  # pyrefly: ignore [missing-module-attribute]
from scipy.stats._mstats_basic import _kendall_p_exact  # pyrefly: ignore [missing-module-attribute]
from scipy.stats._stats_py import _ks_2samp_prob  # pyrefly: ignore [missing-module-attribute]

type Args = tuple[float, ...]
type Values = Sequence[object] | np.ndarray

# keys of the footnotes in `NOTES`: what SciPy uses
BOOST: Final = "scipy_boost"
CDFLIB: Final = "scipy_cdflib"
XSF: Final = "scipy_xsf"
OWN: Final = "scipy"  # its own Python or Cython code
NUMPY: Final = "numpy"

NOTES: Final = {
    BOOST: "The second column is SciPy, which uses Boost.Math here.",
    CDFLIB: "The second column is SciPy, which uses its cdflib here.",
    XSF: "The second column is SciPy, which wraps xsf here.",
    OWN: "The second column is SciPy.",
    NUMPY: "The second column is NumPy.",
}
VERSIONS: Final = {"scipy": scipy.__version__, "numpy": np.__version__}


def columns(
    args: list[Args],
    ints: Collection[int] = (),
    pairs: Collection[int] = (),
    *,
    f32: bool = False,
) -> tuple[np.ndarray, ...]:
    """Contiguous argument columns, with integers at `ints` and complex pairs at `pairs`."""
    xs: list[np.ndarray] = []
    raw = iter(enumerate(zip(*args, strict=True)))
    real = np.float32 if f32 else np.float64
    for i, values in raw:
        if i in pairs:
            # Assign the parts separately to keep the signs of zeros on branch cuts.
            z = np.empty(len(args), dtype=np.complex128)
            z.real, z.imag = values, next(raw)[1]
            xs.append(z)
        else:
            xs.append(np.array(values, dtype=np.int64 if i in ints else real))
    return tuple(xs)


@dataclass(frozen=True)
class ColumnCall:
    f: Callable[..., np.ndarray]
    ints: Sequence[int]
    f32: bool = False
    pairs: Sequence[int] = ()

    def __call__(self, args: list[Args]) -> np.ndarray:
        return self.f(*columns(args, self.ints, self.pairs, f32=self.f32))


def cols(
    f: Callable[..., np.ndarray],
    ints: Sequence[int] = (),
    *,
    f32: bool = False,
    pairs: Sequence[int] = (),
) -> ColumnCall:
    """`f` of the argument columns, with those at `ints` as integers."""
    return ColumnCall(f, ints, f32, pairs)


def each(f: Callable[..., object]) -> Callable[[list[Args]], Values]:
    """`f` of each input, for arguments that are arrays or must be scalars."""
    return lambda args: [f(*a) for a in args]


@dataclass(frozen=True)
class ScalarLastCall:
    """`f` of each input, for an `f` whose last argument must be a scalar integer, with complex
    pairs at `pairs` (see `columns`)."""

    f: Callable[..., object]
    pairs: Collection[int] = ()

    def __call__(self, args: list[Args]) -> list[object]:
        return [self.f(*x, int(n)) for *x, n in zip(*columns(args, pairs=self.pairs))]


def multivariate_cdf(
    n: np.ndarray,
    h: np.ndarray,
    rho: np.ndarray,
    df: np.ndarray | None = None,
    *,
    ar1: bool = False,
) -> np.ndarray:
    """Centered normal or Student t vectors on the equicorrelated and AR(1) box domains."""
    p = np.empty(len(n))
    for i, (d, x, r) in enumerate(zip(n, h, rho, strict=True)):
        lower = None
        if ar1:
            lag = np.full(d, r)
            lag[0] = 1.0
            cov = scipy.linalg.toeplitz(lag.cumprod())
            lower, upper = np.full(d, x - 1), np.full(d, x + 1)
            lower[0], upper[0] = -np.inf, x
            lower[-1], upper[-1] = -x, np.inf
        else:
            cov = np.full((d, d), r)
            np.fill_diagonal(cov, 1.0)
            upper = np.full(d, x)
        if df is None:
            p[i] = st.multivariate_normal.cdf(upper, cov=cov, rng=0)
        else:
            p[i] = st.multivariate_t.cdf(
                upper, shape=cov, df=df[i], lower_limit=lower, random_state=0
            )
    return p


def kolmogn1(n: np.ndarray, x: np.ndarray, *, sf: bool = False) -> np.ndarray:
    # (scipy-stubs types the result of an array `n` as possibly scalar)
    return np.asarray(st.kstwo.sf(x, n) if sf else st.kstwo.cdf(x, n))


def kolmogn2(
    m: np.ndarray, n: np.ndarray, x: np.ndarray, *, sf: bool = False
) -> np.ndarray:
    # SciPy's inclusive tail at the next lattice point gives the strict SF.
    # Let ks_2samp handle failed exact calculations rather than using a rejected probability.
    inside = x < 1
    d = [
        (specs.rounded_lattice_floor(t, int(lcm)) + 1) / lcm
        for t, lcm in zip(x[inside], np.lcm(m[inside], n[inside]), strict=True)
    ]
    upper = np.zeros_like(x)
    upper[inside] = _ks_2samp_prob(d, m[inside], n[inside], "exact", None, "two-sided")
    return upper if sf else 1 - upper


def kendalltau(n: np.ndarray, d: np.ndarray, *, upper: bool = False) -> np.ndarray:
    def tail(n: int, d: float) -> float:
        degree = n * (n - 1) // 2
        k = degree - math.ceil(d) if upper else math.floor(d)
        if k < 0:
            return 0.0
        if k >= degree:
            return 1.0
        return float(_kendall_p_exact(n, degree - k, "greater"))

    return np.fromiter(
        (tail(int(a), k) for a, k in zip(n, d, strict=True)), dtype=float, count=len(d)
    )


def kendalltau_normal(n: np.ndarray, d: np.ndarray, *, upper: bool) -> np.ndarray:
    # SciPy's tie-free asymptotic p-value, in discordant-pair units.
    degree = n * (n - 1) // 2
    k = degree - np.ceil(d) if upper else np.floor(d)
    sigma = np.sqrt(n * (n - 1) * (2 * n + 5) / 72)
    return np.where(
        k < 0, 0.0, np.where(k >= degree, 1.0, sp.ndtr((k - degree / 2) / sigma))
    )


def ansari(
    m: np.ndarray, n: np.ndarray, w: np.ndarray, *, upper: bool = False
) -> np.ndarray:
    def exact(a: np.ndarray, b: np.ndarray, k: np.ndarray) -> np.ndarray:
        # Build a fresh distribution for each input, as in the Rust calls.
        tail = _ABW.sf if upper else _ABW.cdf
        return np.fromiter(
            (
                tail(_ABW(), int(x) + upper, i, j)
                for i, j, x in zip(a, b, k, strict=True)
            ),
            dtype=float,
            count=len(k),
        )

    k = np.floor(w)
    lo, hi = specs.ansari_support(m, n)
    below = k < lo
    inside = ~(below | (k >= hi))
    p = np.where(below, float(upper), float(not upper))
    small = (m < 55) & (n < 55)
    mask = inside & small
    if np.any(mask):
        p[mask] = exact(m[mask], n[mask], k[mask])
    mask = inside & ~small
    if not np.any(mask):
        return p

    # SciPy's untied asymptotic kernel, with the cutoff at the lattice midpoint.
    m, n, k = m[mask], n[mask], k[mask]
    total = m + n
    s = total.astype(float)
    odd = total % 2
    mu = m * (s + 2.0 + odd / s) / 4.0
    var = np.where(
        odd,
        (s + 1.0) * (1.0 + 3.0 / (s * s)),
        (s + 2.0) * (s - 2.0) / (s - 1.0),
    ) * (m.astype(float) * n / 48.0)
    z = (k + 0.5 - mu) / np.sqrt(var)
    p[mask] = sp.ndtr(-z if upper else z)
    return p


def cvm_2samp(
    m: np.ndarray, n: np.ndarray, u: np.ndarray, *, sf: bool = False
) -> np.ndarray:
    if np.all((np.minimum(m, n) >= 64) | (np.maximum(m, n) > 200)):
        # On the large-size and unbalanced domains SciPy's exact table exceeds the timing budget.
        a, b = m.astype(float), n.astype(float)
        p, s = a * b, a + b
        t = (u / p - (4 * p - 1) / 6) / s
        q = _pval_cvm_2samp_asymptotic(t, s, a, b, p, xp=array_namespace(t))
    else:
        # SciPy floors the transformed threshold. Pass the next U lattice point
        # so the inclusive comparison implements a strict SF even in a gap.
        g = np.gcd(m, n)
        stride = np.where((m + n) // g % 2 == 0, 2 * g, g)
        top = (m * n) ** 2
        k = np.floor(u) + 1
        k += (top - k) % stride
        q = _pval_cvm_2samp_exact(k, m, n)
    return q if sf else 1 - q


def mannwhitneyu(
    m: np.ndarray, n: np.ndarray, u: np.ndarray, *, upper: bool = False
) -> np.ndarray:
    # Each input builds its own distribution, as in the Rust calls.
    return np.fromiter(
        (
            _MWU(a, b).sf(np.asarray(math.ceil(k) if upper else a * b - math.floor(k)))
            for a, b, k in zip(m, n, u, strict=True)
        ),
        dtype=float,
        count=len(u),
    )


# SciPy accepts real df, although scipy-stubs types it as int.
def bivariate_t_cdf(h: float, k: float, r: float, nu: float) -> object:
    return st.multivariate_t.cdf(  # pyrefly: ignore [no-matching-overload]
        [h, k], shape=[[1, r], [r, 1]], df=nu, allow_singular=True, random_state=0
    )


def trivariate_t_cdf(
    h: float, k: float, l: float, a: float, b: float, c: float, nu: float
) -> object:
    return st.multivariate_t.cdf(  # pyrefly: ignore [no-matching-overload]
        [h, k, l],
        shape=[[1, a, b], [a, 1, c], [b, c, 1]],
        df=nu,
        allow_singular=True,
        random_state=0,
    )


def levy_stable(name: str, *args: float) -> float:
    """`stats.levy_stable` in the S0 parametrization, which can raise if its integrand is NaN"""
    st.levy_stable.parameterization = "S0"
    try:
        return float(getattr(st.levy_stable, name)(*args))
    except ValueError:
        return math.nan


def logsumexp(*x: float) -> float:
    return sp.logsumexp(x)


def softmax(j: float, *x: float) -> float:
    return sp.softmax(x)[int(j)]


def log_softmax(j: float, *x: float) -> float:
    return sp.log_softmax(x)[int(j)]


def poisson_binom_cdf(k: float, *p: float) -> float | npt.NDArray[np.float64]:
    return st.poisson_binom.cdf(k, p)


def diric(n: np.ndarray, x: np.ndarray) -> np.ndarray:
    return sp.diric(x, n)


def zeta(z: np.ndarray, q: np.ndarray) -> np.ndarray:
    # SciPy's two-argument zeta returns NaN for nonreal z.
    riemann = q == 1
    result = np.empty_like(z)
    result[riemann] = sp.zeta(z[riemann])
    result[~riemann] = sp.zeta(z[~riemann], q[~riemann])
    return result


def roots(
    rule: Callable[..., tuple[np.ndarray, np.ndarray]],
    output: int,
    n: np.ndarray,
    k: np.ndarray,
    *params: np.ndarray,
) -> np.ndarray:
    """Select one-based node or weight k of each rule."""
    return np.array(
        [rule(m, *p)[output][j - 1] for m, j, *p in zip(n, k, *params, strict=True)]
    )


# SciPy's shifted Jacobi takes p, q (our generalized Gegenbauer), not alpha, beta.
ROOTS: Final = {
    "jacobi": sp.roots_jacobi,
    "gengegenbauer": sp.roots_sh_jacobi,
    "legendre": sp.roots_legendre,
    "sh_legendre": sp.roots_sh_legendre,
    "chebyshev_t": sp.roots_chebyt,
    "chebyshev_u": sp.roots_chebyu,
    "chebyshev_c": sp.roots_chebyc,
    "chebyshev_s": sp.roots_chebys,
    "sh_chebyshev_t": sp.roots_sh_chebyt,
    "sh_chebyshev_u": sp.roots_sh_chebyu,
    "gegenbauer": sp.roots_gegenbauer,
    "genlaguerre": sp.roots_genlaguerre,
    "laguerre": sp.roots_laguerre,
    "hermite_h": sp.roots_hermite,
    "hermite_he": sp.roots_hermitenorm,
}


# by spec name: the SciPy (or NumPy) version, and the key of its footnote
FUNCS: Final[dict[str, tuple[Callable[[list[Args]], Values], str]]] = {
    **{
        f"roots_{name}.{i}": (cols(partial(roots, rule, i), ints=(0, 1)), OWN)
        for name, rule in ROOTS.items()
        for i in range(2)
    },
    "ansari": (cols(ansari, (0, 1)), OWN),
    "ansaric": (cols(partial(ansari, upper=True), (0, 1)), OWN),
    "bivariate_t_cdf": (each(bivariate_t_cdf), OWN),
    "trivariate_t_cdf": (each(trivariate_t_cdf), OWN),
    "cdf_cvm_2samp": (cols(cvm_2samp, (0, 1)), OWN),
    "sf_cvm_2samp": (cols(partial(cvm_2samp, sf=True), (0, 1)), OWN),
    "hyp0f0": (cols(np.exp), NUMPY),
    "hyp0f0#c": (cols(np.exp, pairs=(0,)), NUMPY),
    "kendalltau": (cols(kendalltau, (0,)), OWN),
    "kendalltauc": (cols(partial(kendalltau, upper=True), (0,)), OWN),
    "kendalltau#normal": (cols(partial(kendalltau_normal, upper=False), (0,)), OWN),
    "kendalltauc#normal": (cols(partial(kendalltau_normal, upper=True), (0,)), OWN),
    "kolmogn2": (cols(kolmogn2, (0, 1)), OWN),
    "kolmogn2c": (cols(partial(kolmogn2, sf=True), (0, 1)), OWN),
    "mannwhitneyu": (cols(mannwhitneyu, (0, 1)), OWN),
    "mannwhitneyuc": (cols(partial(mannwhitneyu, upper=True), (0, 1)), OWN),
    "zeta#c": (cols(zeta, pairs=(0,)), XSF),
    "kolmogn1": (cols(kolmogn1, ints=(0,)), OWN),
    "kolmogn1c": (cols(partial(kolmogn1, sf=True), ints=(0,)), OWN),
    "ellip_harm": (cols(sp.ellip_harm, ints=(2, 3)), OWN),
    "ellip_harm_2": (cols(sp.ellip_harm_2, ints=(2, 3)), OWN),
    "ellip_normal": (cols(sp.ellip_normal, ints=(2, 3)), OWN),
    "bessel_j_prime": (ScalarLastCall(sp.jvp), OWN),
    "bessel_y_prime": (ScalarLastCall(sp.yvp), OWN),
    "bessel_i_prime": (ScalarLastCall(sp.ivp), OWN),
    "bessel_k_prime": (ScalarLastCall(sp.kvp), OWN),
    "bessel_j_prime#c": (ScalarLastCall(sp.jvp, pairs={1}), OWN),
    "bessel_y_prime#c": (ScalarLastCall(sp.yvp, pairs={1}), OWN),
    "bessel_i_prime#c": (ScalarLastCall(sp.ivp, pairs={1}), OWN),
    "bessel_k_prime#c": (ScalarLastCall(sp.kvp, pairs={1}), OWN),
    "hankel_1_prime": (ScalarLastCall(sp.h1vp, pairs={1}), OWN),
    "hankel_2_prime": (ScalarLastCall(sp.h2vp, pairs={1}), OWN),
    "bdtrik": (cols(sp.bdtrik), BOOST),
    "bdtrin": (cols(sp.bdtrin), BOOST),
    "btdtria": (cols(sp.btdtria), BOOST),
    "btdtrib": (cols(sp.btdtrib), BOOST),
    "fdtridfd": (cols(sp.fdtridfd), CDFLIB),
    "ncfdtr": (cols(sp.ncfdtr), BOOST),
    "ncfdtri": (cols(sp.ncfdtri), BOOST),
    "ncfdtridfd": (cols(sp.ncfdtridfd), CDFLIB),
    "ncfdtridfn": (cols(sp.ncfdtridfn), CDFLIB),
    "ncfdtrinc": (cols(sp.ncfdtrinc), CDFLIB),
    "nbdtrik": (cols(sp.nbdtrik), BOOST),
    "nbdtrin": (cols(sp.nbdtrin), BOOST),
    "pdtrik": (cols(sp.pdtrik), BOOST),
    "stdtr": (cols(sp.stdtr), BOOST),
    "stdtri": (cols(sp.stdtrit), BOOST),
    "stdtridf": (cols(sp.stdtridf), CDFLIB),
    "nctdtr": (cols(sp.nctdtr), BOOST),
    "nctdtrit": (cols(sp.nctdtrit), BOOST),
    "nctdtridf": (cols(sp.nctdtridf), CDFLIB),
    "nctdtrinc": (cols(sp.nctdtrinc), CDFLIB),
    "chdtriv": (cols(sp.chdtriv), BOOST),
    "chndtr": (cols(sp.chndtr), BOOST),
    "chndtri": (cols(sp.chndtrix), BOOST),
    "chndtridf": (cols(sp.chndtridf), BOOST),
    "chndtrinc": (cols(sp.chndtrinc), BOOST),
    "polygamma": (cols(sp.polygamma), OWN),
    "multigammaln": (ScalarLastCall(sp.multigammaln), OWN),
    "multivariate_normal_cdf": (cols(multivariate_cdf, ints=(0,)), OWN),
    "multivariate_t_cdf": (cols(multivariate_cdf, ints=(0,)), OWN),
    "multivariate_t_cdf#ar1": (
        cols(partial(multivariate_cdf, ar1=True), ints=(0,)),
        OWN,
    ),
    "genhyperbolic_cdf": (cols(st.genhyperbolic.cdf), OWN),
    "genhyperbolic_sf": (cols(st.genhyperbolic.sf), OWN),
    "geninvgauss_cdf": (cols(st.geninvgauss.cdf), OWN),
    "geninvgauss_sf": (cols(st.geninvgauss.sf), OWN),
    "levy_stable_cdf": (each(partial(levy_stable, "cdf")), OWN),
    "levy_stable_pdf": (each(partial(levy_stable, "pdf")), OWN),
    "levy_stable_sf": (each(partial(levy_stable, "sf")), OWN),
    "studentized_range_cdf": (cols(st.studentized_range.cdf), OWN),
    "studentized_range_sf": (cols(st.studentized_range.sf), OWN),
    "studentized_range_icdf": (cols(st.studentized_range.ppf), OWN),
    "studentized_range_isf": (cols(st.studentized_range.isf), OWN),
    "betaincc": (cols(sp.betaincc), BOOST),
    "betainccinv": (cols(sp.betainccinv), BOOST),
    "diric": (cols(diric), OWN),
    "softplus": (cols(sp.softplus), OWN),
    "softplus#f32": (cols(sp.softplus, f32=True), OWN),
    "powm1": (cols(sp.powm1), BOOST),
    "logaddexp": (cols(np.logaddexp), NUMPY),
    "logaddexp#f32": (cols(np.logaddexp, f32=True), NUMPY),
    "logaddexp2": (cols(np.logaddexp2), NUMPY),
    "logaddexp2#f32": (cols(np.logaddexp2, f32=True), NUMPY),
    "sinc": (cols(np.sinc), NUMPY),
    "logsumexp": (each(logsumexp), OWN),
    "softmax": (each(softmax), OWN),
    "log_softmax": (each(log_softmax), OWN),
    "poisson_binom_cdf": (each(poisson_binom_cdf), XSF),
    **{
        f"nchypergeom_{family}_{kind}": (cols(getattr(dist, kind), ints=(1, 2, 3)), OWN)
        for family, dist in (
            ("fisher", st.nchypergeom_fisher),
            ("wallenius", st.nchypergeom_wallenius),
        )
        for kind in ("pmf", "cdf", "sf")
    },
}


def adapter(name: str, note: str) -> Callable[[list[Args]], Values]:
    return FUNCS[f"{name}#normal" if note == "kt_arb" else name][0]


def evaluate(name: str, args: list[Args], note: str = "") -> list[complex]:
    """The SciPy (or NumPy) results of the spec `name` (a key of `FUNCS`)."""
    # like the other implementations, without warnings (e.g. of `quad` in `ellip_harm_2`)
    with np.errstate(all="ignore"), warnings.catch_warnings(action="ignore"):
        ys = adapter(name, note)(args)
    return [
        complex(y) if isinstance(y, complex) else float(y)
        for y in np.asarray(ys).tolist()
    ]
