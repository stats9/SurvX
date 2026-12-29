"""Models by name on the vertical axis, with one point and its interval in every panel: the figure of compare_models() and the ranking of model_scan()."""
import numpy as np

from ._figure import PALETTE, _Ruler

BEST, OTHER = PALETTE[1], "#666666"


def draw_rows(d, labels, panels, reference=None, marked=None, plain=None):
    """Draws the rows from top to bottom. panels: (title, value, lower, upper) with one value for each row (missing: not drawn). reference: the place of a dashed
    line, or one for every panel. marked: for every panel the row that is drawn as an orange diamond (-1: none). plain: the rows drawn as
    open grey circles."""
    k, n = len(labels), len(panels)
    if d.o["ax"] is None and d.o["figsize"] is None:
        rows = -(-n // (n if n <= 3 else 2 if n == 4 else 3 if n <= 9 else 4))
        d.o["figsize"] = (6.3 if n < 3 else 7.2, max(2.6, 1.4 + rows * (0.5 + 0.28 * k)))
    d.legend_options = None                                       # every model is named at its own row
    d.series(labels, col=[OTHER if plain is not None and plain[i] else PALETTE[0] for i in range(k)], lty=["-"] * k)
    axes, y = d.panels([p[0] for p in panels]), np.arange(k, 0, -1)
    for j, (ax, (_, value, lower, upper)) in enumerate(zip(axes, panels)):
        if reference is not None:
            d.reference_line(ax, x=reference[j] if isinstance(reference, (list, np.ndarray)) else reference)
        for i in range(k):
            ax.axhline(y[i], color="#EBEBEB", linewidth=0.8, zorder=0.1)
            if not np.isfinite(value[i]):
                continue
            best = marked is not None and marked[j] == i
            if d.on("interval") and np.isfinite([lower[i], upper[i]]).all():
                d._keep(d.bands, i, ax.hlines(y[i], lower[i], upper[i], color=BEST if best else d.col[i], linestyle=d.lty[i], linewidth=d.lwd[i], zorder=2))
            a, = ax.plot(value[i], y[i], linestyle="none", color=BEST if best else d.col[i], marker=d.marker[i] or ("D" if best else "o"), markersize=5, zorder=2.2,
                         **({"markerfacecolor": "white"} if plain is not None and plain[i] else {}))
            d._keep(d.lines, i, a)
        seen = np.r_[value, lower, upper] if d.on("interval") else np.asarray(value, dtype=float)
        seen = np.r_[seen[np.isfinite(seen)], [reference[j] if isinstance(reference, (list, np.ndarray)) else reference] if reference is not None and d.on("reference") else []]
        if len(seen):
            low, high = float(seen.min()), float(seen.max())
            room = 0.05 * (high - low) or 0.01
            ax.set_xlim(low - room, high + room)
        ruler, font = _Ruler(d.fig), ax.yaxis.get_major_ticks()[0].label1.get_fontproperties()
        first = j % d.ncol == 0
        width = (0.42 * axes[0].get_window_extent(ruler.renderer).width if n == 1 else 0.3 * d.fig.bbox.width) if d.own else np.inf
        ax.set_yticks(y, [""] * k if not first else [ruler.wrap(str(v), width, font) for v in labels] if d.own else labels)
        ax.tick_params(axis="y", length=0)
        ax.set_ylim(0.5, k + 0.5)
