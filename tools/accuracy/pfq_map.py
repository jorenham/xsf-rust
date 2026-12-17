"""Plot where `hyppfq` returns `None`, and its accuracy elsewhere, for p <= 4 and q <= 3, and for
p = q + 1 with 4 <= q <= 7.

Usage (from the repository root; or `just pfq-map`):

    uv run --project tools tools/accuracy/pfq_map.py [--no-cache] [--jobs N] [--per-bin N]

Writes `docs/img/hyppfq-error.svg` and `docs/img/hyppfq-none.svg`, with a panel per p and q, and a
last row of panels for the larger p = q + 1, and a table of each pFq in `docs/hyppfq.md`.
Each panel bins random inputs by z (on a signed log scale) and by the scale s of the parameters,
which are uniform in [-s, s]. Their `-int` variants are the same for p >= 2, but with
a_2 = a_1 + k, for a random integer k in [-3, 3]. The references are those of `specs.py`, cached
as in `accuracy.py`.
"""

import argparse
import itertools
import math
import random
import unicodedata
from pathlib import Path
from typing import Any, Final

import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
import specs
from matplotlib import colormaps
from matplotlib.colors import BoundaryNorm, ListedColormap, Normalize
from matplotlib.layout_engine import ConstrainedLayoutEngine
from matplotlib.patches import Patch, Rectangle

import accuracy

P_MAX: Final = 4
Q_MAX: Final = 3
# the q of the last row, of p = q + 1, as many as the columns of the grid above it
DIAGONAL_QS: Final = range(Q_MAX + 1, 2 * (Q_MAX + 1))

# the spec (and so the reference) of each p and q
SPECS: Final = {
    (0, 0): "hyp0f0",
    (1, 0): "hyp1f0",
    (0, 1): "hyp0f1",
    (1, 1): "hyp1f1",
    **{(p, q): f"hyppfq#{p}f{q}" for p, q in [(3, 0), (3, 1), (4, 0), (4, 1), (4, 2)]},
    (2, 0): "hyp2f0",
    (2, 1): "hyp2f1",
    (0, 2): "hyp0f2",
    (1, 2): "hyp1f2",
    (2, 2): "hyp2f2",
    (3, 2): "hyp3f2",
    **{(p, Q_MAX): f"hyppfq#{p}f{Q_MAX}" for p in range(P_MAX + 1)},
    # (`specs.r_hyppfq` takes any p = q + 1, but not every such p has its own spec)
    **{(q + 1, q): "hyppfq#8f7" for q in DIAGONAL_QS},
}

# |z| in [10^Z_MIN, 10^Z_MAX], in Z_BINS bins on each side of 0; x = sign(z) (log10|z| - Z_MIN)
Z_MIN: Final = -3
Z_MAX: Final = 6
Z_BINS: Final = 27
X_MAX: Final = Z_MAX - Z_MIN
# for p = q + 1, the single-point columns at these z, right of the others, `POINT_GAP` apart and
# `POINT_WIDTH` wide (in x)
POINT_ZS: Final = (-1.0, 1.0)
POINT_WIDTH: Final = 1.0
POINT_GAP: Final = 0.5
NCOLS: Final = 2 * Z_BINS + len(POINT_ZS)
# s in [10^S_MIN, 10^S_MAX], in S_BINS bins
S_MIN: Final = -2
S_MAX: Final = 2
S_BINS: Final = 12
# the height over the width of the panels of p = q + 1; the others are as high, and narrower by
# the width of the single points, so that x has the same scale in all panels
PANEL_ASPECT: Final = 0.8

# a_2 = a_1 + k in the maps of a_i that differ by integers, with |k| <= K_MAX
K_MAX: Final = 3

# the domain index in the cache file names of the references, without and with a_2 = a_1 + k
MAP_DOMAINS: Final = {False: 100, True: 101}
EPS: Final = 2.0**-52
# Patterns distinguish these cells from solid color bins even in grayscale.
# the bins without inputs, where it is complex, in both maps
COMPLEX: Final = {"facecolor": "0.85", "hatch": "..", "hatchcolor": "0.3"}
NONE: Final = {"facecolor": "white", "hatch": "----", "hatchcolor": "black"}
NOREF: Final = {"facecolor": "white", "hatch": "xxxx", "hatchcolor": "black"}
NAN: Final = {"facecolor": "magenta", "hatch": r"\\\\", "hatchcolor": "black"}
UNSAMPLED: Final = {"facecolor": "white", "hatch": "////", "hatchcolor": "0.6"}
# the legend entries, in order
KEYS: Final[dict[str, dict[str, Any]]] = {
    "no None": {"facecolor": "white"},
    "None": NONE,
    "no reference": NOREF,
    "complex": COMPLEX,
    "Some(NaN)": NAN,
    "not sampled": UNSAMPLED,
}
# the share of None maps 0 to white, and the rest to `Reds` from this fraction on, which is
# clearly darker than white
REDS_MIN: Final = 0.25

type Grid = np.ndarray[tuple[int, int], np.dtype[np.float64]]
type Mask = np.ndarray[tuple[int, int], np.dtype[np.bool_]]
type Panel = tuple[Grid, Grid, Mask]


def inputs(
    p: int, q: int, per_bin: int, int_diff: bool
) -> list[tuple[int, int, accuracy.Args]]:
    """`per_bin` random inputs (a_1, ..., a_p, b_1, ..., b_q, z) of each bin (i, j) of z and
    s, except where z >= 1 for p = q + 1, and where z > 0 for p > q + 1, where it is complex. For
    p = q + 1, the columns 2 * Z_BINS + k have z = `POINT_ZS[k]`. If `int_diff`, then
    a_2 = a_1 + k for a random integer k in [-K_MAX, K_MAX]."""
    rng = random.Random(f"{p}F{q}-int" if int_diff else f"{p}F{q}")
    out: list[tuple[int, int, accuracy.Args]] = []
    dx, ds = X_MAX / Z_BINS, (S_MAX - S_MIN) / S_BINS
    for i in range(2 * Z_BINS + (len(POINT_ZS) if p == q + 1 else 0)):
        x0 = -X_MAX + i * dx
        if i < 2 * Z_BINS and (
            (p == q + 1 and x0 >= -Z_MIN) or (p > q + 1 and x0 >= 0)
        ):
            continue
        for j in range(S_BINS):
            for _ in range(per_bin):
                if i < 2 * Z_BINS:
                    x = rng.uniform(x0, x0 + dx)
                    z = math.copysign(10 ** (abs(x) + Z_MIN), x)
                else:
                    z = POINT_ZS[i - 2 * Z_BINS]
                s = 10 ** rng.uniform(S_MIN + j * ds, S_MIN + (j + 1) * ds)
                ab = [rng.uniform(-s, s) for _ in range(p + q)]
                if int_diff:
                    # (a_1 on a grid of 2^-46, so that a_1 + k is exact for |a_1 + k| < 2^7)
                    ab[0] = round(ab[0] * 2**46) / 2**46
                    ab[1] = ab[0] + rng.randint(-K_MAX, K_MAX)
                out.append((i, j, (*ab, z)))
    return out


def errors(
    ys: list[accuracy.DumpValue], refs: list[accuracy.Ref | str]
) -> list[float | None]:
    """The error of each result that is not `None` and has a reference, else None."""
    return [
        None
        if y == accuracy.UNSUPPORTED or isinstance(ref, str)
        else accuracy.error(y, ref)
        for y, ref in zip(ys, refs, strict=True)
    ]


def grids(
    pts: list[tuple[int, int, accuracy.Args]],
    ys: list[accuracy.DumpValue],
    errs: list[float | None],
) -> Panel:
    """The geometric mean of the errors in eps of each bin, as in `accuracy.stats` (NaN where it
    has no inputs, all are `None`, or the others have no reference or an infinite error), and the
    share of `None` (NaN where it has no inputs), and the bins containing `Some(NaN)`."""
    bins: dict[tuple[int, int], list[float]] = {}
    nones: dict[tuple[int, int], list[bool]] = {}
    nans = np.zeros((S_BINS, NCOLS), dtype=np.bool_)
    for (i, j, _), y, e in zip(pts, ys, errs, strict=True):
        nones.setdefault((i, j), []).append(y == accuracy.UNSUPPORTED)
        if y == accuracy.UNSUPPORTED:
            continue
        if math.isnan(y.real):
            nans[j, i] = True
        elif e is not None:
            bins.setdefault((i, j), []).append(e)
    err = np.full((S_BINS, NCOLS), np.nan)
    none = np.full((S_BINS, NCOLS), np.nan)
    for (i, j), es in bins.items():
        stats = accuracy.stats(es)
        if stats and stats[1] is not None:
            err[j, i] = stats[1] / EPS
    for (i, j), ns in nones.items():
        none[j, i] = sum(ns) / len(ns)
    return err, none, nans


def summary(ys: list[accuracy.DumpValue], errs: list[float | None]) -> list[str]:
    """The number of inputs and of `None`, and the peak and gmean of the errors of the other
    results that have a reference, as in `docs/accuracy.md`."""
    found = [e for e in errs if e is not None]
    peak, gmean, ninf, _ = accuracy.stats(found) or (None, None, 0, 0)
    nones = ys.count(accuracy.UNSUPPORTED)
    return [
        f"{len(ys):,}",
        f"{nones:,}",
        *accuracy.mark([accuracy.fmt(peak, ninf), accuracy.fmt(gmean)]),
    ]


def width(cell: str) -> int:
    """The display width of `cell`, with wide characters such as `accuracy.BAD_MARK` as two."""
    return sum(1 + (unicodedata.east_asian_width(c) in "WF") for c in cell)


def markdown_table(head: list[str], rows: list[list[str]]) -> str:
    """A markdown table with padded columns, the first aligned left and the others right."""
    widths = [max(map(width, col)) for col in zip(head, *rows, strict=True)]
    rules = ["-" * widths[0], *("-" * (w - 1) + ":" for w in widths[1:])]

    def pad(row: list[str]) -> list[str]:
        first, *rest = row
        return [
            first + " " * (widths[0] - width(first)),
            *(" " * (w - width(c)) + c for c, w in zip(rest, widths[1:], strict=True)),
        ]

    lines = [pad(head), rules, *map(pad, rows)]
    return "\n".join(f"| {' | '.join(line)} |" for line in lines)


def plot(
    panels: dict[tuple[int, int], Panel],
    rows: list[list[tuple[int, int]]],
    none: bool,
    title: str,
    path: Path,
    levels: list[float],
) -> None:
    """A panel per p and q in `rows`: the share of `None`, or the gmean of the error.
    A bin without inputs is dotted: there it is complex. The error map hatches the bins where all
    results are `None` or no reference exists, and both maps hatch bins with a `Some(NaN)`. The
    narrow columns at the right of the panels of p = q + 1 are the single points z = -1 and z = 1;
    the space around them is hatched."""
    fig, axes = plt.subplots(
        len(rows),
        Q_MAX + 1,
        figsize=(10.8, 2.2 * len(rows)),
        sharey=True,
        layout=ConstrainedLayoutEngine(wspace=0, hspace=0),
    )
    if none:
        fig.suptitle(f"hyppfq: share of None{title}")
        reds = colormaps["Reds"](np.linspace(REDS_MIN, 1, 256))
        norm, cmap, label = Normalize(0, 1), ListedColormap(reds), "share of None"
    else:
        fig.suptitle(f"hyppfq: gmean of the relative error{title}")
        norm = BoundaryNorm(levels, len(levels) - 1)
        cmap = colormaps["viridis"].resampled(len(levels) - 1)
        label = r"gmean relative error ($\varepsilon$)"
    cmap = cmap.with_extremes(under="white", bad=COMPLEX["facecolor"])
    # the legend entries of what occurs in this figure
    shown: set[str] = set()
    # the columns of each image, and its x range: the bins of z, then each single point z
    xs = [X_MAX + (k + 1) * POINT_GAP + k * POINT_WIDTH for k in range(len(POINT_ZS))]
    x_end = xs[-1] + POINT_WIDTH
    blocks = [
        (slice(0, 2 * Z_BINS), -X_MAX, X_MAX),
        *(
            (slice(2 * Z_BINS + k, 2 * Z_BINS + k + 1), x, x + POINT_WIDTH)
            for k, x in enumerate(xs)
        ),
    ]
    ticks = [-X_MAX, Z_MIN, 0, -Z_MIN, X_MAX, *(x + POINT_WIDTH / 2 for x in xs)]
    labels = [
        f"$-10^{{{Z_MAX}}}$",
        "$-1$",
        f"$\\pm 10^{{{Z_MIN}}}$",
        "$1$",
        f"$10^{{{Z_MAX}}}$",
        *(f"$z = {z:.0f}$" for z in POINT_ZS),
    ]
    im = None
    for (row, col), ax in np.ndenumerate(axes):
        p, q = rows[row][col]
        ax.set_title(f"{p}F{q}")
        err_all, share_all, nans = panels[p, q]
        points = p == q + 1
        x_max = x_end if points else X_MAX
        ax.set_xlim(-X_MAX, x_max)
        ax.set_box_aspect(PANEL_ASPECT * (x_end + X_MAX) / (x_max + X_MAX))
        ax.set_anchor("W")
        n = len(ticks) if points else -len(POINT_ZS)
        ax.set_xticks(ticks[:n], labels[:n])
        ax.tick_params(labelbottom=row == len(rows) - 1)
        if points:
            # (under the images: what they leave blank right of the grid)
            ax.axvspan(X_MAX, x_end, lw=0, zorder=-1, **UNSAMPLED)
            shown.add("not sampled")
        for cols, x0, x1 in blocks if points else blocks[:1]:
            kw = {
                "extent": (x0, x1, S_MIN, S_MAX),
                "origin": "lower",
                "aspect": "auto",
                "interpolation": "nearest",
            }
            err, share, nan = err_all[:, cols], share_all[:, cols], nans[:, cols]
            if none:
                overlays = ()
                # (0 below the norm, so white)
                im = ax.imshow(
                    np.where(share == 0, -1, share), cmap=cmap, norm=norm, **kw
                )
            else:
                overlays = (
                    ("None", share == 1),
                    ("no reference", np.isnan(err) & (share < 1) & ~nan),
                )
                # (saturated at the outer levels)
                im = ax.imshow(
                    np.clip(err, levels[0], levels[-1]), cmap=cmap, norm=norm, **kw
                )
            dx, dy = (x1 - x0) / share.shape[1], (S_MAX - S_MIN) / S_BINS
            if np.isnan(share).any():
                shown.add("complex")
            # (it is complex in whole columns of z, so dot each run of them at once)
            runs = np.diff(np.r_[False, np.isnan(share).all(axis=0), False])
            for i0, i1 in np.flatnonzero(runs).reshape(-1, 2):
                xy, width = (x0 + i0 * dx, S_MIN), (i1 - i0) * dx
                ax.add_patch(Rectangle(xy, width, S_MAX - S_MIN, lw=0)).set(**COMPLEX)
            if none and (share == 0).any():
                shown.add("no None")
            for key, mask in (*overlays, ("Some(NaN)", nan)):
                if mask.any():
                    shown.add(key)
                for j, i in np.argwhere(mask):
                    xy = (x0 + i * dx, S_MIN + j * dy)
                    ax.add_patch(Rectangle(xy, dx, dy, lw=0)).set(**KEYS[key])
    for ax in axes[-1]:
        # (the end labels stay inside the axis, those next to the center extend away from it, and
        # those of the single points are rotated, to fit)
        for tick, ha in zip(
            ax.get_xticklabels(), ["left", "right", "center", "left", "right"]
        ):
            tick.set_horizontalalignment(ha)
        for tick in ax.get_xticklabels()[-len(POINT_ZS) :]:
            tick.set_rotation(90)
        ax.set_xlabel("z")
    for ax in axes[:, 0]:
        ax.set_yticks(
            range(S_MIN, S_MAX + 1), [f"$10^{{{k}}}$" for k in range(S_MIN, S_MAX + 1)]
        )
        ax.set_ylabel("s")
    assert im is not None
    bar = fig.colorbar(im, ax=axes, label=label, shrink=0.5, panchor=False)
    if not none:
        bar.set_ticks(levels, labels=[f"{v:.0f}" for v in levels])
    handles = [
        Patch(edgecolor="0.5", label=key, **style)
        for key, style in KEYS.items()
        if key in shown
    ]
    fig.legend(handles=handles, loc="outside lower center", ncols=len(handles))
    fig.savefig(path, metadata={"Date": None})


def main() -> None:
    ap = argparse.ArgumentParser(
        description=__doc__.splitlines()[0] if __doc__ else None
    )
    ap.add_argument("--no-cache", action="store_true", help="recompute all references")
    ap.add_argument("--jobs", type=int, default=8, help="reference worker processes")
    ap.add_argument("--per-bin", type=int, default=16, help="random inputs per bin")
    opts = ap.parse_args()
    mp.mp.dps = 30
    # the figure pairs: with a_2 = a_1 + k or not, the file and title suffixes, and the least p
    figures = [(False, "", "", 0), (True, "-int", ", $a_2 = a_1 + k$", 2)]
    pts = {
        (pq, int_diff): inputs(*pq, opts.per_bin, int_diff)
        for int_diff, *_, p_min in figures
        for pq in SPECS
        if pq[0] >= p_min
    }
    lines = [(f"hyppfq{p}", args) for ((p, _), _), xs in pts.items() for *_, args in xs]
    ys = iter(accuracy.run_dump([*accuracy.build_rust(), "xsf"], lines))
    jobs = [
        accuracy.Job(
            specs.BY_NAME[SPECS[pq]], MAP_DOMAINS[int_diff], [a for *_, a in xs]
        )
        for (pq, int_diff), xs in pts.items()
    ]
    refs = accuracy.compute_refs(jobs, not opts.no_cache, opts.jobs)
    outs = {key: list(itertools.islice(ys, len(xs))) for key, xs in pts.items()}
    errs = {key: errors(outs[key], rs) for key, rs in zip(pts, refs, strict=True)}
    panels = {key: grids(xs, outs[key], errs[key]) for key, xs in pts.items()}
    sums = {key: summary(outs[key], errs[key]) for key in pts}
    # the color levels of the error in eps: powers of 4 up to the largest bin of all maps, but at
    # most 2^52, where no digits are left
    top = min(
        max(np.nanmax(err, initial=1.0) for err, _, _ in panels.values()), 2.0**52
    )
    levels = [1.0, 4.0]
    while levels[-1] < top:
        levels.append(4 * levels[-1])
    plt.rcParams["svg.hashsalt"] = "hyppfq"
    page = accuracy.ROOT / "docs" / "hyppfq.md"
    text = page.read_text()
    for int_diff, suffix, title, p_min in figures:
        sub = {pq: v for (pq, i), v in panels.items() if i == int_diff}
        rows = [[(p, q) for q in range(Q_MAX + 1)] for p in range(p_min, P_MAX + 1)]
        rows.append([(q + 1, q) for q in DIAGONAL_QS])
        for none, name in [(False, "error"), (True, "none")]:
            path = accuracy.ROOT / "docs" / "img" / f"hyppfq-{name}{suffix}.svg"
            plot(sub, rows, none, title, path, levels)
        table = markdown_table(
            ["pFq", "N", "None", "peak", "gmean"],
            [[f"{p}F{q}", *sums[(p, q), int_diff]] for row in rows for p, q in row],
        )
        # (between the marker comments of this figure pair)
        begin, end = (f"<!-- {k} hyppfq{suffix} table -->" for k in ("begin", "end"))
        before, found_begin, rest = text.partition(begin)
        _, found_end, after = rest.partition(end)
        assert found_begin and found_end, f"{page} lacks {begin} or {end}"
        text = f"{before}{begin}\n\n{table}\n\n{end}{after}"
    page.write_text(text)


if __name__ == "__main__":
    main()
