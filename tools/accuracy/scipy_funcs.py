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

import warnings
from collections.abc import Callable, Collection, Sequence
from dataclasses import dataclass
from functools import cache, partial
from typing import Final

import numpy as np
import scipy
import scipy.special as sp
import scipy.stats as st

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

    def __call__(self, args: list[Args]) -> np.ndarray:
        return self.f(*columns(args, self.ints, f32=self.f32))


def cols(
    f: Callable[..., np.ndarray], ints: Sequence[int] = (), *, f32: bool = False
) -> ColumnCall:
    """`f` of the argument columns, with those at `ints` as integers."""
    return ColumnCall(f, ints, f32)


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
    rng = np.random.default_rng(0)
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
            p[i] = st.multivariate_normal.cdf(upper, cov=cov, rng=rng)
        else:
            p[i] = st.multivariate_t.cdf(
                upper, shape=cov, df=df[i], lower_limit=lower, random_state=rng
            )
    return p


def roots(
    rule: Callable[..., tuple[np.ndarray, np.ndarray]],
    output: int,
    n: np.ndarray,
    k: np.ndarray,
    *params: np.ndarray,
) -> np.ndarray:
    """Select one-based node or weight k, computing each rule once per batch."""
    compute = cache(rule)
    return np.array(
        [compute(m, *p)[output][j - 1] for m, j, *p in zip(n, k, *params, strict=True)]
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
    "kolmogn1": (cols(lambda n, x: st.kstwo.cdf(x, n), ints=(0,)), OWN),
    "kolmogn1c": (cols(lambda n, x: st.kstwo.sf(x, n), ints=(0,)), OWN),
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
    "betaincc": (cols(sp.betaincc), BOOST),
    "betainccinv": (cols(sp.betainccinv), BOOST),
    "diric": (cols(lambda n, x: sp.diric(x, n)), OWN),
    "softplus": (cols(sp.softplus), OWN),
    "softplus#f32": (cols(sp.softplus, f32=True), OWN),
    "powm1": (cols(sp.powm1), BOOST),
    "logaddexp": (cols(np.logaddexp), NUMPY),
    "logaddexp#f32": (cols(np.logaddexp, f32=True), NUMPY),
    "logaddexp2": (cols(np.logaddexp2), NUMPY),
    "logaddexp2#f32": (cols(np.logaddexp2, f32=True), NUMPY),
    "sinc": (cols(np.sinc), NUMPY),
    "logsumexp": (each(lambda *x: sp.logsumexp(x)), OWN),
    "softmax": (each(lambda j, *x: sp.softmax(x)[int(j)]), OWN),
    "log_softmax": (each(lambda j, *x: sp.log_softmax(x)[int(j)]), OWN),
    "poisson_binom_cdf": (each(lambda k, *p: st.poisson_binom.cdf(k, p)), XSF),
    **{
        f"nchypergeom_{family}_{kind}": (cols(getattr(dist, kind), ints=(1, 2, 3)), OWN)
        for family, dist in (
            ("fisher", st.nchypergeom_fisher),
            ("wallenius", st.nchypergeom_wallenius),
        )
        for kind in ("pmf", "cdf", "sf")
    },
}


def evaluate(name: str, args: list[Args]) -> list[complex]:
    """The SciPy (or NumPy) results of the spec `name` (a key of `FUNCS`)."""
    # like the other implementations, without warnings (e.g. of `quad` in `ellip_harm_2`)
    with np.errstate(all="ignore"), warnings.catch_warnings(action="ignore"):
        ys = FUNCS[name][0](args)
    return [
        complex(y) if isinstance(y, complex) else float(y)
        for y in np.asarray(ys).tolist()
    ]
