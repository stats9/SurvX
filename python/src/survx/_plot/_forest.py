"""The forest plot of the effects of a regression model: one point with its confidence interval per coefficient."""
import numpy as np

from .. import _core
from ..results import Table
from ._figure import PALETTE, _matplotlib, _Ruler


def axis_of_ratios(ax, low, high, which="x"):
    """A logarithmic axis with plain numbers: 1, 2 and 5 of every decade, or equally spaced round numbers when the axis covers less than a decade."""
    ticker, axis = _matplotlib().ticker, getattr(ax, which + "axis")
    getattr(ax, f"set_{which}scale")("log")
    if high < 10 * low:
        axis.set_major_locator(ticker.FixedLocator([v for v in _core.pretty(low, high, 6) if v > 0]))
    else:
        axis.set_major_locator(ticker.LogLocator(10, subs=(1, 2, 5) if high < 1e3 * low else (1,), numticks=9 if high < 1e12 * low else 6))
    axis.set_major_formatter(ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    axis.set_minor_locator(ticker.NullLocator())


def draw_forest(d, labels, estimate, lower, upper, reference, ratio):
    """Draws the effects from top to bottom; ratio: on a logarithmic axis unless the user gives xscale. An effect or limit that is not finite is left
    out. Returns the table of the figure."""
    k = len(labels)
    if d.o["ax"] is None and d.o["figsize"] is None:
        d.o["figsize"] = (6.3, max(2.6, 1.6 + 0.3 * k))
    d.legend_options = None                                       # every effect is named at its own row
    d.series(labels, col=[PALETTE[0]] * k, lty=["-"] * k)
    if d.scale["x"] is None:
        d.scale["x"] = "log" if ratio else "linear"
    ax, = d.panels()
    y = np.arange(k, 0, -1)
    d.reference_line(ax, x=reference)
    for i in range(k):
        if d.on("interval") and np.isfinite([lower[i], upper[i]]).all():
            d._keep(d.bands, i, ax.hlines(y[i], lower[i], upper[i], color=d.col[i], linestyle=d.lty[i], linewidth=d.lwd[i], zorder=2))
        a, = ax.plot([estimate[i]] if np.isfinite(estimate[i]) else [], [y[i]] if np.isfinite(estimate[i]) else [], linestyle="none", color=d.col[i],
                     marker=d.marker[i] or "o", markersize=5, zorder=2.2)
        d._keep(d.lines, i, a)
    seen = np.r_[estimate, lower, upper] if d.on("interval") else np.asarray(estimate)
    seen = np.r_[seen[np.isfinite(seen) & ((seen > 0) | (not ratio))], reference]
    low, high = float(seen.min()), float(seen.max())
    if low == high:
        low, high = (low / 2, high * 2) if ratio else (low - 1, high + 1)
    if d.scale["x"] == "log":
        low, high = low / (high / low) ** 0.04, high * (high / low) ** 0.04
        ax.set_xlim(low, high)
        if d.ticks["x"] is None:
            d.scale["x"] = None                                   # the axis is set here, with ticks in plain numbers
            axis_of_ratios(ax, *(d.limits["x"] or (low, high)))
    else:
        ax.set_xlim(low - 0.04 * (high - low), high + 0.04 * (high - low))
    ruler, font = _Ruler(d.fig), ax.yaxis.get_major_ticks()[0].label1.get_fontproperties()
    room = 0.42 * ax.get_window_extent(ruler.renderer).width if d.own else np.inf
    ax.set_yticks(y, [ruler.wrap(str(v), room, font) for v in labels] if d.own else labels)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(0.5, k + 0.5)
    return Table({"term": np.array(labels, dtype=object), "estimate": np.asarray(estimate), "lower": np.asarray(lower), "upper": np.asarray(upper)})
