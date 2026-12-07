"""Benchmark xsf-rust against xsf (C++) over the domains of specs.py.

Both programs time the same distinct inputs from a scrambled Sobol net, repeated to target
`MIN_SECONDS` of time per run for each program. The table uses the least time per program over
`REPEATS` interleaved runs within `BUDGET`, divided by the total number of calls.

SciPy and NumPy time array calls on the same inputs where a matching API is available
and xsf has no timing command.

Run `just bench` to write docs/performance.md, or pass function names or `--section TITLE`
to print a filtered report.
"""

import argparse
import fcntl
import math
import os
import platform
import re
import signal
import subprocess
import sys
import time
import warnings
import zlib
from collections.abc import Callable, Generator, Iterator
from contextlib import contextmanager
from dataclasses import dataclass
from decimal import ROUND_CEILING, Decimal
from functools import partial
from itertools import pairwise
from pathlib import Path
from statistics import median
from typing import Final

import fuzz_diff
import numpy as np
import scipy_funcs
import specs
from domain_diff import (
    BUDGET,
    CACHE,
    MIN_SECONDS,
    REPEATS,
    best_seconds,
    parse_seconds,
    positive,
    sample,
)
from scipy import special as sp
from scipy import stats as st
from scipy._lib._array_api import array_namespace
from scipy.stats._hypotests import (
    _pval_cvm_2samp_asymptotic,  # pyrefly: ignore [missing-module-attribute]
    _pval_cvm_2samp_exact,  # pyrefly: ignore [missing-module-attribute]
)
from scipy.stats._mannwhitneyu import _MWU  # pyrefly: ignore [missing-module-attribute]
from scipy.stats._morestats import _ABW  # pyrefly: ignore [missing-module-attribute]
from scipy.stats._mstats_basic import _kendall_p_exact  # pyrefly: ignore [missing-module-attribute]
from scipy.stats._stats_py import _attempt_exact_2kssamp  # pyrefly: ignore [missing-module-attribute]

import accuracy

# This Sobol net lets the Bessel-zero domains fit repeated runs in the timing budget.
DEFAULT_POINTS: Final = 2**7
# Use a fraction of the target to reduce probe noise without timing a full run.
PROBE_SECONDS: Final = MIN_SECONDS / REPEATS
# A batch this size amortizes ufunc dispatch for cheap functions such as erf.
SCIPY_BATCH_POINTS: Final = 2**10
# Each multivariate CDF input runs its own integration.
SCIPY_MULTIVARIATE_BATCH_POINTS: Final = 1
SCIPY_ALIASES: Final = {
    "airy_integrals": "itairy",
    "airy_scaled": "airye",
    "bessel_i": "iv",
    "bessel_i0": "i0",
    "bessel_i0e": "i0e",
    "bessel_i1": "i1",
    "bessel_i1e": "i1e",
    "bessel_ie": "ive",
    "bessel_j": "jv",
    "bessel_j0": "j0",
    "bessel_j1": "j1",
    "bessel_je": "jve",
    "bessel_k": "kv",
    "bessel_k0": "k0",
    "bessel_k0e": "k0e",
    "bessel_k1": "k1",
    "bessel_k1e": "k1e",
    "bessel_ke": "kve",
    "bessel_y": "yv",
    "bessel_y0": "y0",
    "bessel_y1": "y1",
    "bessel_ye": "yve",
    "eval_chebyshev_c": "eval_chebyc",
    "eval_chebyshev_s": "eval_chebys",
    "eval_chebyshev_t": "eval_chebyt",
    "eval_chebyshev_u": "eval_chebyu",
    "eval_gengegenbauer": "eval_sh_jacobi",
    # SciPy's Hermite ufuncs take integer degrees.
    "eval_hermite_h_l": "eval_hermite",
    "eval_hermite_he_l": "eval_hermitenorm",
    "eval_sh_chebyshev_t": "eval_sh_chebyt",
    "eval_sh_chebyshev_u": "eval_sh_chebyu",
    "hankel_1": "hankel1",
    "hankel_1e": "hankel1e",
    "hankel_2": "hankel2",
    "hankel_2e": "hankel2e",
    "hypu": "hyperu",
    "it1i0k0": "iti0k0",
    "it1j0y0": "itj0y0",
    "legendre_p#c": "eval_legendre",
    "modified_fresnel_minus": "modfresnelm",
    "modified_fresnel_plus": "modfresnelp",
    "oblate_aswfa": "obl_ang1_cv",
    "oblate_aswfa_nocv": "obl_ang1",
    "oblate_radial1": "obl_rad1_cv",
    "oblate_radial1_nocv": "obl_rad1",
    "oblate_radial2": "obl_rad2_cv",
    "oblate_radial2_nocv": "obl_rad2",
    "oblate_segv": "obl_cv",
    "pmv": "lpmv",
    "pow_rising": "poch",
    "prolate_aswfa": "pro_ang1_cv",
    "prolate_aswfa_nocv": "pro_ang1",
    "prolate_radial1": "pro_rad1_cv",
    "prolate_radial1_nocv": "pro_rad1",
    "prolate_radial2": "pro_rad2_cv",
    "prolate_radial2_nocv": "pro_rad2",
    "prolate_segv": "pro_cv",
    "riemann_zeta": "zeta",
    "struve_h": "struve",
    "struve_l": "modstruve",
    "tukeylambdacdf": "tklmbda",
}
SCIPY_EXCLUDED_SPECS: Final = {
    # SciPy's shifted Jacobi uses different parameters and normalization.
    "eval_sh_jacobi",
    "eval_sh_jacobi#c",
    # SciPy's corresponding wrappers only accept real inputs.
    "ellipj.0#c",
    "ellipj.1#c",
    "ellipj.2#c",
    "ellipj.3#c",
    "sph_legendre_p#c",
    "trigamma#c",
    # SciPy's two-argument zeta returns NaN for nonreal z.
    "zeta#c",
}
# These APIs require a scalar last argument.
SCIPY_GROUPED: Final[dict[str, Callable[..., object]]] = {
    "bessel_i_prime": sp.ivp,
    "bessel_j_prime": sp.jvp,
    "bessel_k_prime": sp.kvp,
    "bessel_y_prime": sp.yvp,
    "hankel_1_prime": sp.h1vp,
    "hankel_2_prime": sp.h2vp,
    "multigammaln": sp.multigammaln,
}


def kolmogp(x: np.ndarray) -> object:
    return -st.kstwobign.pdf(x)


def kolmogn2(
    m: np.ndarray, n: np.ndarray, x: np.ndarray, *, sf: bool = False
) -> object:
    def exact_two_sample_tail(a: int, b: int, d: float) -> float:
        g = math.gcd(a, b)
        lcm = a // g * b
        h = specs.rounded_lattice_floor(d, lcm) + 1
        upper = (
            _attempt_exact_2kssamp(a, b, g, h / lcm, "two-sided")[2]
            if h <= lcm
            else 0.0
        )
        return upper if sf else 1 - upper

    return np.fromiter(
        (
            exact_two_sample_tail(int(a), int(b), float(d))
            for a, b, d in zip(m, n, x, strict=True)
        ),
        dtype=float,
        count=len(x),
    )


def kendalltau(n: np.ndarray, d: np.ndarray, *, upper: bool = False) -> object:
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
) -> object:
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
) -> object:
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
) -> object:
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
        [h, k], shape=[[1, r], [r, 1]], df=nu, allow_singular=True
    )


def trivariate_t_cdf(
    h: float, k: float, l: float, a: float, b: float, c: float, nu: float
) -> object:
    return st.multivariate_t.cdf(  # pyrefly: ignore [no-matching-overload]
        [h, k, l], shape=[[1, a, b], [a, 1, c], [b, c, 1]], df=nu, allow_singular=True
    )


def smirnovc(n: np.ndarray, x: np.ndarray) -> object:
    return st.ksone.cdf(x, n)


def smirnovci(n: np.ndarray, p: np.ndarray) -> object:
    return st.ksone.ppf(p, n)


def smirnovp(n: np.ndarray, x: np.ndarray) -> object:
    return -st.ksone.pdf(x, n)


def von_mises_cdf(k: np.ndarray, x: np.ndarray) -> object:
    return st.vonmises.cdf(x, k)


SCIPY_WRAPPERS: Final[dict[str, Callable[..., object]]] = {
    "ansari": ansari,
    "ansaric": partial(ansari, upper=True),
    "assoc_legendre_p": sp.assoc_legendre_p,
    "assoc_legendre_p_norm": partial(sp.assoc_legendre_p, norm=True),
    "bivariate_t_cdf": np.vectorize(bivariate_t_cdf, otypes=[float]),
    "cdf_cvm_2samp": cvm_2samp,
    "cosine_cdf": st.cosine.cdf,
    "cosine_invcdf": st.cosine.ppf,
    "genhyperbolic_logpdf": st.genhyperbolic.logpdf,
    "genhyperbolic_pdf": st.genhyperbolic.pdf,
    "geninvgauss_logpdf": st.geninvgauss.logpdf,
    "geninvgauss_pdf": st.geninvgauss.pdf,
    "hyp0f0": np.exp,
    "kendalltau": kendalltau,
    "kendalltauc": partial(kendalltau, upper=True),
    "kolmogc": st.kstwobign.cdf,
    "kolmogci": st.kstwobign.ppf,
    "kolmogp": kolmogp,
    "kolmogn2": kolmogn2,
    "kolmogn2c": partial(kolmogn2, sf=True),
    "lambertw": sp.lambertw,
    "legendre_p": sp.legendre_p,
    "mannwhitneyu": mannwhitneyu,
    "mannwhitneyuc": partial(mannwhitneyu, upper=True),
    "sf_cvm_2samp": partial(cvm_2samp, sf=True),
    "smirnovc": smirnovc,
    "smirnovci": smirnovci,
    "smirnovp": smirnovp,
    "sph_bessel_i": sp.spherical_in,
    "sph_bessel_i_prime": partial(sp.spherical_in, derivative=True),
    "sph_bessel_j": sp.spherical_jn,
    "sph_bessel_j_prime": partial(sp.spherical_jn, derivative=True),
    "sph_bessel_k": sp.spherical_kn,
    "sph_bessel_k_prime": partial(sp.spherical_kn, derivative=True),
    "sph_bessel_y": sp.spherical_yn,
    "sph_bessel_y_prime": partial(sp.spherical_yn, derivative=True),
    "sph_harm_y": sp.sph_harm_y,
    "sph_legendre_p": sp.sph_legendre_p,
    "stirling2": sp.stirling2,
    "trigamma": partial(sp.polygamma, 1),  # polygamma of order one
    "trivariate_t_cdf": np.vectorize(trivariate_t_cdf, otypes=[float]),
    "von_mises_cdf": von_mises_cdf,
    "zeta": sp.zeta,
}
# SciPy returns NaN for pbwa outside its supported argument range.
SCIPY_UNIFORM_LIMITS: Final = {"pbwa": 5}
SCIPY_OUTPUT_SUFFIX: Final = re.compile(r"(?:\[([0-9]+)\]|\.([0-9]+))$")
SCIPY_INT_ARGS: Final = {
    # The custom binomial samplers leave dom.dists empty.
    "bdtr": (1,),
    "bdtrc": (1,),
    "bdtri": (1,),
    # These custom samplers also leave dom.dists empty.
    "assoc_legendre_p": (0, 1),
    "assoc_legendre_p_norm": (0, 1),
    "kendalltau": (0,),
    "kendalltauc": (0,),
    "ansari": (0, 1),
    "ansaric": (0, 1),
    "cdf_cvm_2samp": (0, 1),
    "sf_cvm_2samp": (0, 1),
    "mannwhitneyu": (0, 1),
    "mannwhitneyuc": (0, 1),
    "sph_harm_y": (0, 1),
    "sph_legendre_p": (0, 1),
    "stirling2": (0, 1),
}
NS_PER_SECOND: Final = 10**9  # nanoseconds in one second
SLOW_RATIO: Final = 2.0
FAST_MARK: Final = "\u26a1"  # high voltage, a yellow emoji
SCIPY_MARK: Final = "\u2021"
CPU_CORE_LIST: Final = Path("/sys/devices/cpu_core/cpus")
# Fixed rather than in the temp directory, which can differ between sessions.
BENCH_LOCK: Final = Path("/tmp/xsf-rust-bench.lock")
NO_TURBO: Final = Path("/sys/devices/system/cpu/intel_pstate/no_turbo")
REPORT: Final = accuracy.ROOT / "docs" / "performance.md"

HEADER: Final = """\
# Performance

Nanoseconds per call of xsf-rust and the C++ [xsf](https://github.com/scipy/xsf)
(commit [`{short}`](https://github.com/scipy/xsf/tree/{commit})) over the
[accuracy domains](accuracy.md), with up to {points:,} scrambled Sobol points per domain.

Typical spread across repeats was {spread}. Absolute times vary by run and machine,
so compare ratios.

- **inputs** counts distinct inputs from the Sobol points.
- **scipy (ns)** and **{scipy_mark}** cells in **xsf (ns)** show SciPy or NumPy array time
  per input where xsf has no timing command, including adapter work (e.g. negating a pdf)
  and output allocation. Each multi-output SciPy timing includes computing and allocating all outputs.
- **ratio** is xsf-rust time divided by reference time, and **±** its estimated uncertainty.
- **{bad}** marks intervals entirely at or above {slow:g}x and **{good}** intervals entirely
  at or below {fast:g}x, before rounding. The faster time is bold when the times differ
  at the displayed precision.
- **{na}** indicates an unavailable timing or ratio.

Of {total:,} domains, {cpp_count:,} compared against xsf and {scipy_count:,} against SciPy/NumPy.
Intervals at or above {slow:g}x: {slower:,}, at or below {fast:g}x: {faster:,}.
"""

METHOD: Final = """\
## Method

- CPU `{cpu}`
- Timing affinity is {affinity}
- Rust compiler `{rustc}` (release profile)
{cpp_compiler}- xsf-rust and xsf repeat calls on the same inputs to target {seconds:g} s per run. The table
  uses the least time from {repeats} interleaved runs for each, divided by its number of calls.
- Where xsf has no timing command, SciPy `{scipy}` / NumPy `{numpy}` targets the same run
  duration and uses the best of {repeats} separate runs. Every call, including grouped and
  non-ufunc calls, repeats inputs where the probe allows, in batches of up to {batch:,}.
  Input arrays are prepared before timing.
- Each timing's relative spread across repeats is the median run time divided by the
  minimum, minus one.
  The typical spread is the median across all timings. The ratio's ± radius covers the range
  from Rust minimum / reference median to Rust median / reference minimum.
  Marks and counts use the symmetric interval ratio ± radius before rounding; the displayed
  radius also covers the rounding of the ratio.
- Run `just bench` to regenerate this report. It needs `cargo`, `g++`, `uv`, and internet
  access for the first download of xsf.
"""


@dataclass(frozen=True)
class Timing:
    ns: float
    spread: float

    @classmethod
    def from_runs(cls, seconds: list[float], calls: int) -> Timing:
        best = min(seconds)
        return cls(best * NS_PER_SECOND / calls, median(seconds) / best - 1)


@dataclass(frozen=True)
class Ratio:
    value: float
    uncertainty: float

    @property
    def mark(self) -> str:
        if self.value - self.uncertainty >= SLOW_RATIO:
            return accuracy.BAD_MARK
        if self.value + self.uncertainty <= 1 / SLOW_RATIO:
            return FAST_MARK
        return ""


@dataclass(frozen=True)
class Result:
    spec: specs.Spec
    domain: str
    inputs: int
    rust: Timing | None
    cpp: Timing | None
    scipy: Timing | None

    @property
    def reference(self) -> Timing | None:
        return self.cpp or self.scipy

    @property
    def ratio(self) -> Ratio | None:
        if self.rust is None or (reference := self.reference) is None:
            return None
        value = self.rust.ns / reference.ns
        uncertainty = value * max(
            self.rust.spread, reference.spread / (1 + reference.spread)
        )
        return Ratio(value, uncertainty)


def cpu_model() -> str:
    if platform.system() == "Darwin":
        return subprocess.check_output(
            ["sysctl", "-n", "machdep.cpu.brand_string"], text=True
        ).strip()
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        for line in cpuinfo.read_text().splitlines():
            key, _, value = line.partition(":")
            if key.strip() == "model name":
                return value.strip()
    return platform.processor() or platform.machine()


@contextmanager
def measurement_lock() -> Generator[None]:
    """Hold the host-wide benchmark lock, so that concurrent runs measure one at a time."""
    # (read-only, so that any user can lock it)
    with open(os.open(BENCH_LOCK, os.O_RDONLY | os.O_CREAT, 0o666)) as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            accuracy.log("waiting for another benchmark to finish measuring")
            fcntl.flock(lock, fcntl.LOCK_EX)
        yield


def pin_cpu() -> str:
    if not hasattr(os, "sched_setaffinity"):
        return "unavailable on this platform"
    try:
        allowed = os.sched_getaffinity(0)
        performance: set[int] = set()
        kind = "core type unknown"
        if CPU_CORE_LIST.is_file():
            if spans := CPU_CORE_LIST.read_text().strip():
                for span in spans.split(","):
                    first, _, last = span.partition("-")
                    performance.update(range(int(first), int(last or first) + 1))
                kind = "outside the performance-core list"
            else:
                kind = "performance-core list is empty"
        preferred = allowed & performance
        cpu = max(preferred or allowed)
        os.sched_setaffinity(0, {cpu})
    except OSError as error:
        return f"unavailable ({error})"
    return f"CPU {cpu} ({'performance core' if preferred else kind})"


@contextmanager
def turbo_off() -> Generator[str]:
    """Turn turbo off while measuring, if the user may, and restore it afterwards."""
    try:
        original = NO_TURBO.read_text()
    except OSError:
        yield "left unchanged (unknown)"
        return
    if original.strip() == "1":
        yield "already off"
        return
    # The kernel can clamp min_perf_pct when turbo turns off.
    min_perf = NO_TURBO.with_name("min_perf_pct")
    try:
        original_min = min_perf.read_text()
    except FileNotFoundError:
        original_min = None
    try:
        NO_TURBO.write_text("1\n")
    except OSError as error:
        yield f"left unchanged ({error})"
        return
    # SIGTERM exits through the finally below, like SIGINT.
    previous = signal.signal(
        signal.SIGTERM, lambda *_: sys.exit("terminated by SIGTERM")
    )
    try:
        yield "off for this run"
    finally:
        # Ignore SIGTERM and SIGINT until both settings are restored.
        previous_int = signal.signal(signal.SIGINT, signal.SIG_IGN)
        signal.signal(signal.SIGTERM, signal.SIG_IGN)
        NO_TURBO.write_text(original)
        if original_min is not None:
            try:
                if min_perf.read_text() != original_min:
                    min_perf.write_text(original_min)
            except OSError as error:
                accuracy.log(
                    f"warning: could not restore min_perf_pct to {original_min.strip()} ({error})"
                )
        signal.signal(signal.SIGTERM, previous)
        signal.signal(signal.SIGINT, previous_int)


def significant(ns: float) -> str:
    """Format nanoseconds to three significant digits in decimal notation."""
    return f"{Decimal(f'{ns:.2e}'):,f}"


def ratio_cells(estimate: Ratio) -> tuple[str, str]:
    center = f"{estimate.value:#.3g}"
    rounded = Decimal(center)
    unit = Decimal(1).scaleb(int(rounded.as_tuple().exponent))
    radius = Decimal(str(estimate.uncertainty)) + abs(
        Decimal(str(estimate.value)) - rounded
    )
    outward = max(unit, radius.quantize(unit, rounding=ROUND_CEILING))
    return f"{estimate.mark}{center}x", f"{outward:f}"


def row(*cells: str) -> str:
    return "| " + " | ".join(cell.replace("|", r"\|") for cell in cells) + " |"


def table(results: list[Result]) -> str:
    has_cpp = any(r.cpp is not None for r in results)
    columns = (
        "function",
        "domain",
        "inputs",
        "xsf-rust (ns)",
        "xsf (ns)" if has_cpp else "scipy (ns)",
        "ratio",
        "\u00b1",
    )
    rows = []
    for r in results:
        ref = r.reference
        rust, reference = (
            accuracy.NA if t is None else significant(t.ns) for t in (r.rust, ref)
        )
        # bold the faster time, unless both are equal at the displayed precision
        if r.rust is not None and ref is not None and rust != reference:
            if r.rust.ns < ref.ns:
                rust = f"**{rust}**"
            else:
                reference = f"**{reference}**"
        if has_cpp and r.scipy is not None:
            reference += SCIPY_MARK
        ratio = radius = accuracy.NA
        if (estimate := r.ratio) is not None:
            ratio, radius = ratio_cells(estimate)
        rows.append(
            (
                f"`{r.spec.name}`",
                r.domain,
                f"{r.inputs:,}",
                rust,
                reference,
                ratio,
                radius,
            )
        )
    kept = [
        i
        for i, column in enumerate(zip(*rows, strict=True))
        if any(cell != accuracy.NA for cell in column)
    ]
    alignment = ("---", "---", "---:", "---:", "---:", "---:", ":---")
    return "\n".join(
        row(*(cells[i] for i in kept)) for cells in (columns, alignment, *rows)
    )


def render(
    results: list[Result],
    points: int,
    cpu: str,
    affinity: str,
    rustc: str,
    gxx: str | None,
) -> str:
    compared = [(r, ratio) for r in results if (ratio := r.ratio) is not None]
    scipy_count = sum(r.scipy is not None for r, _ in compared)
    spreads = [
        timing.spread
        for r in results
        for timing in (r.rust, r.reference)
        if timing is not None
    ]
    out = [
        HEADER.format(
            short=accuracy.XSF_COMMIT[:7],
            commit=accuracy.XSF_COMMIT,
            points=points,
            bad=accuracy.BAD_MARK,
            good=FAST_MARK,
            na=accuracy.NA,
            scipy_mark=SCIPY_MARK,
            cpp_count=len(compared) - scipy_count,
            scipy_count=scipy_count,
            slow=SLOW_RATIO,
            fast=1 / SLOW_RATIO,
            spread=f"{median(spreads):.2%}" if spreads else accuracy.NA,
            slower=sum(ratio.mark == accuracy.BAD_MARK for _, ratio in compared),
            faster=sum(ratio.mark == FAST_MARK for _, ratio in compared),
            total=len(results),
        ).rstrip("\n")
    ]
    for headings, sec in accuracy.sections(results, lambda r: r.spec):
        out += [*headings, table(sec)]
    cpp_compiler = ""
    if gxx is not None:
        flags = " ".join(accuracy.CPP_FLAGS)
        cpp_compiler = f"- C++ compiler `{gxx}` (`{flags}`, as in SciPy's wheels)\n"
    out.append(
        METHOD.format(
            cpu=cpu,
            affinity=affinity,
            rustc=rustc,
            cpp_compiler=cpp_compiler,
            seconds=MIN_SECONDS,
            repeats=REPEATS,
            batch=SCIPY_BATCH_POINTS,
            **scipy_funcs.VERSIONS,
        ).rstrip("\n")
    )
    return "\n\n".join(out) + "\n"


def repetitions(command: list[str], inp: str) -> int:
    # Use the probe only to choose the repeat count for the measured rounds.
    count = 1
    try:
        while True:
            cmd = [*command, str(count)]
            elapsed = parse_seconds(accuracy.feed(cmd, inp, BUDGET))
            if elapsed is None:
                return 0
            if elapsed >= PROBE_SECONDS:
                # Confirm the batch to reduce the effect of a slow probe.
                confirmed = parse_seconds(accuracy.feed(cmd, inp, BUDGET))
                if confirmed is None:
                    return 0
                if confirmed >= PROBE_SECONDS:
                    return math.ceil(count * MIN_SECONDS / min(elapsed, confirmed))
            count *= 2
    except subprocess.SubprocessError:
        return 0


def scipy_call(
    spec: specs.Spec, dom: specs.Domain, arity: int
) -> Callable[..., object] | None:
    name = spec.func
    if (
        spec.name in SCIPY_EXCLUDED_SPECS
        or name.startswith("_")
        or spec.name not in (name, f"{name}#c")
        and spec.name not in scipy_funcs.FUNCS
    ):
        return None
    if f := SCIPY_GROUPED.get(name):
        return f
    if dom.note == "kt_arb":
        return partial(kendalltau_normal, upper=name == "kendalltauc")
    if entry := scipy_funcs.FUNCS.get(spec.name):
        # The remaining accuracy adapters call SciPy separately for each input.
        adapter, _ = entry
        return adapter if isinstance(adapter, scipy_funcs.ColumnCall) else None
    output = None
    if match := SCIPY_OUTPUT_SUFFIX.search(name):
        output = int(match[1] or match[2])
        name = name[: match.start()]
    if (limit := SCIPY_UNIFORM_LIMITS.get(name)) is not None and (
        dom.sampler is not None
        or any(
            not isinstance(dist, specs.U) or not -limit <= dist.lo <= dist.hi <= limit
            for dist in dom.dists
        )
    ):
        return None
    target = (
        SCIPY_ALIASES.get(dom.call)
        or SCIPY_ALIASES.get(spec.name)
        or SCIPY_ALIASES.get(name, name)
    )
    if f := SCIPY_WRAPPERS.get(target):
        return f
    f = getattr(sp, target, None)
    if not isinstance(f, np.ufunc) or f.nin != arity:
        return None
    if f.nout == 1:
        return f if output is None else None
    return f if output is not None and output < f.nout else None


class ScipyCallError(RuntimeError):
    """An error raised by the SciPy call itself."""


def time_scipy(
    f: Callable[..., object],
    cols: tuple[np.ndarray, ...],
    grouped: bool,
    batch_points: int,
) -> Timing:
    deadline = time.perf_counter() + BUDGET
    groups: list[tuple[tuple[np.ndarray, ...], tuple[int, ...]]] = []
    if grouped:
        *group_cols, scalars = cols
        for value in np.unique(scalars):
            mask = scalars == value
            groups.append((tuple(col[mask] for col in group_cols), (int(value),)))
    else:
        groups.append((cols, ()))

    def prepare_batches(
        max_tiles: int,
    ) -> tuple[list[tuple[np.ndarray | int, ...]], int]:
        prepared: list[tuple[np.ndarray | int, ...]] = []
        points = 0
        for arrays, scalar in groups:
            size = len(arrays[0])
            if size > batch_points:
                prepared.extend(
                    (*[col[i : i + batch_points] for col in arrays], *scalar)
                    for i in range(0, size, batch_points)
                )
            else:
                tiles = min(max_tiles, batch_points // size)
                if tiles > 1:
                    arrays = tuple(np.tile(col, tiles) for col in arrays)
                prepared.append((*arrays, *scalar))
                size *= tiles
            points += size
        return prepared, points

    batches, size = prepare_batches(1)

    def elapsed(count: int) -> float:
        end = start = time.perf_counter()
        if start >= deadline:
            raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        for _ in range(count):
            for batch in batches:
                try:
                    f(*batch)
                except (
                    ArithmeticError,
                    RuntimeError,
                    TypeError,
                    ValueError,
                    sp.SpecialFunctionError,
                ) as error:
                    raise ScipyCallError(str(error)) from error
                end = time.perf_counter()
                if end > deadline:
                    raise TimeoutError(f"exceeded {BUDGET:g} s timing budget")
        return end - start

    probe = elapsed(1)
    # Cap repetition using the time for one pass over all of the distinct inputs.
    max_tiles = int(PROBE_SECONDS / probe) if probe else batch_points
    if max_tiles > 1:
        batches, tiled_size = prepare_batches(max_tiles)
        if tiled_size > size:
            probe = elapsed(1)
        size = tiled_size

    count = 1
    while probe < PROBE_SECONDS:
        count *= 2
        probe = elapsed(count)
    count = math.ceil(count * MIN_SECONDS / probe)
    return Timing.from_runs([elapsed(count) for _ in range(REPEATS)], size * count)


def scipy_timing(
    spec: specs.Spec, dom: specs.Domain, xs: list[accuracy.Args], desc: str
) -> Timing | None:
    pairs = {
        i
        for i, pair in enumerate(pairwise(spec.args))
        if pair in specs.COMPLEX_ARG_PAIRS
    }
    if (f := scipy_call(spec, dom, len(spec.args) - len(pairs))) is None:
        return None
    ints = {
        i
        for i, dist in enumerate(dom.dists)
        if isinstance(dist, (specs.Int, specs.ILU))
    }
    ints.update(SCIPY_INT_ARGS.get(spec.func, ()))
    if dom.call.endswith("_l"):
        ints.add(0)
    if isinstance(f, scipy_funcs.ColumnCall):
        ints.update(f.ints)
        f = f.f
    cols = scipy_funcs.columns(xs, ints, pairs, f32=spec.f32)
    batch_points = (
        SCIPY_MULTIVARIATE_BATCH_POINTS
        if spec.func in {"multivariate_normal_cdf", "multivariate_t_cdf"}
        else SCIPY_BATCH_POINTS
    )
    with np.errstate(all="ignore"), warnings.catch_warnings(action="ignore"):
        try:
            # Time the full call regardless of the requested output.
            return time_scipy(f, cols, spec.func in SCIPY_GROUPED, batch_points)
        except (ScipyCallError, TimeoutError) as error:
            accuracy.log(f"{spec.name} [{desc}]: SciPy timing unavailable ({error})")
            return None


def measure(
    chosen: list[specs.Spec], rust: list[str], cpp: list[str], points: int, seed: str
) -> Iterator[Result]:
    started: set[str] = set()
    for spec in chosen:
        if spec.section not in started:
            accuracy.log(f"measuring {spec.section}")
            started.add(spec.section)
        for i, dom in enumerate(spec.domains):
            desc = dom.desc(spec.args)
            domain_seed = zlib.crc32(f"{seed}:{spec.name}: {desc}".encode())
            xs = sample(spec.name, i, min(points, dom.bench_n or points), domain_seed)
            inp = accuracy.dump_input([(dom.call or spec.func, x) for x in xs])
            has_cpp = spec.cpp and dom.cpp
            cmds = [rust, cpp] if has_cpp else [rust]
            # Each program gets its own repeat count, so neither exceeds the budget.
            counts = [repetitions(cmd, inp) for cmd in cmds]
            runs: list[list[float]] = [[] for _ in cmds]
            best = (
                best_seconds(
                    [[*cmd, str(n)] for cmd, n in zip(cmds, counts, strict=True)],
                    inp,
                    runs=runs,
                )
                if all(counts)
                else None
            )
            rust_timing, cpp_timing = None, None
            if best is None or not all(best):
                accuracy.log(f"{spec.name} [{desc}]: timing unavailable")
            else:
                rust_timing, *other = (
                    Timing.from_runs(seconds, len(xs) * n)
                    for seconds, n in zip(runs, counts, strict=True)
                )
                cpp_timing = other[0] if other else None
            scipy = None if has_cpp else scipy_timing(spec, dom, xs, desc)
            domain = dom.pretty(spec.args)
            if scipy is not None and dom.note == "kt_arb":
                domain += "<br>SciPy normal approximation"
            yield Result(spec, domain, len(xs), rust_timing, cpp_timing, scipy)


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    ap.add_argument(
        "functions", nargs="*", help="spec or function names; print to stdout"
    )
    ap.add_argument(
        "--section", help="only this section and its subgroups; print to stdout"
    )
    ap.add_argument(
        "--points",
        type=positive,
        default=DEFAULT_POINTS,
        help="Sobol points per domain, rounded up to a power of 2 (default: %(default)s)",
    )
    # Match domain-diff's default seed so it can reuse the same samples
    # when the rounded point counts also match.
    ap.add_argument("--seed", default="0", help="the seed of the inputs")
    opts = ap.parse_intermixed_args()
    only = set(opts.functions)
    if unknown := only - {n for s in specs.SPECS for n in (s.name, s.func)}:
        ap.error(f"unknown spec or function: {', '.join(sorted(unknown))}")
    titles: set[str] = set()
    if opts.section is not None:
        if opts.section not in specs.SECTIONS:
            ap.error(f"unknown section: {opts.section}")
        group = None
        for title, level in specs.SECTIONS.items():
            if level == accuracy.GROUP_LEVEL:
                group = title
            if opts.section in (title, group):
                titles.add(title)
    chosen = [
        s
        for s in specs.SPECS
        if s.domains
        and (not only or only & {s.name, s.func})
        and (opts.section is None or s.section in titles)
    ]
    if not chosen:
        ap.error("no domains match the selection")

    CACHE.mkdir(parents=True, exist_ok=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", accuracy.HERE / "target"))
    rust = [str(fuzz_diff.build(accuracy.ROOT, target.resolve())), "xsf", "time"]
    compiler = (
        accuracy.cpp_compiler()
        if any(s.cpp and d.cpp for s in chosen for d in s.domains)
        else None
    )
    cpp = [*accuracy.build_cpp(compiler), "time"] if compiler is not None else []

    points = 1 << (opts.points - 1).bit_length()
    with measurement_lock():
        affinity = pin_cpu()
        with turbo_off() as turbo:
            results = list(measure(chosen, rust, cpp, points, opts.seed))
    rustc = os.environ.get("RUSTC", os.environ.get("CARGO_BUILD_RUSTC", "rustc"))
    rustc_version = subprocess.check_output([rustc, "--version"], text=True).strip()
    gxx = compiler.version.splitlines()[0] if compiler is not None else None
    md = render(
        results, points, cpu_model(), f"{affinity}. Turbo {turbo}", rustc_version, gxx
    )
    if only or opts.section is not None:
        print(md, end="")
    else:
        REPORT.write_text(md, encoding="utf-8")
        accuracy.log(f"wrote {REPORT}")


if __name__ == "__main__":
    main()
