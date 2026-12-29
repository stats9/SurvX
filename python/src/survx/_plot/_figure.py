"""The common arguments, the drawing surface and the returned object of every figure.

A figure is a method that receives a Drawing and draws curves on it::

    @figure(kind=("a", "b"))
    def plot(self, d, kind="a", mark_times=True):
        d.texts(title="...", xlab="Time", ylab="Survival probability")
        d.series(names)
        ax, = d.panels()
        d.step(ax, i, time, value)
        d.band(ax, i, time, lower, upper)
        return table_of_the_curves

The decorator adds the arguments of COMMON to the signature, checks them, and places title, subtitle, caption and legend after the drawing.
matplotlib is imported when a figure is drawn. Its global settings are never changed, and plt.show() is never called. All arithmetic of
this module is the layout of the page; the numbers of the curves come from the result (ADR-010).
"""
import functools
import inspect
import math
import numbers

import numpy as np

from .. import _core
from .._args import AUTO, is_colour, public
from .._errors import InvalidInputError, InvalidTypeError

# Okabe & Ito (2008), Color universal design: eight colours that stay distinct in the common forms of colour blindness
PALETTE = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000", "#F0E442")
LINES = ("-", (0, (5, 2)), (0, (1, 1.4)), (0, (6, 2, 1, 2)), (0, (9, 2.5)), (0, (3, 1.2, 1, 1.2, 1, 1.2)), (0, (2.5, 1)))
MARKERS = ("o", "s", "^", "D", "v", "P", "X", "*")
STYLE = {"font.size": 9.0, "axes.titlesize": 9.0, "axes.labelsize": 9.0, "xtick.labelsize": 8.0, "ytick.labelsize": 8.0, "legend.fontsize": 8.0,
         "axes.linewidth": 0.8, "xtick.major.width": 0.8, "ytick.major.width": 0.8, "axes.spines.top": False, "axes.spines.right": False,
         "axes.grid": False, "figure.facecolor": "white", "axes.facecolor": "white"}
GREY, NOTE = "#595959", "#404040"
SAFE = 0.93                                  # of the page for a line of text: letters are up to 6% wider at another resolution
MARGIN, GAP = 6.0, 5.0                       # points: edge of the page, and between the blocks of the page
SCALES = ("linear", "log", "percent")
LEGEND_KEYS = ("loc", "ncol", "title", "labels", "order", "lwd", "fontsize")
OUTSIDE = ("below", "above", "right")

# name -> default of the arguments that every figure has, in this order after its own arguments
COMMON = {"title": AUTO, "subtitle": AUTO, "xlab": AUTO, "ylab": AUTO, "caption": AUTO, "xlim": None, "ylim": None, "xticks": None, "yticks": None,
          "xscale": None, "yscale": None, "interval": True, "reference": True, "shade": True, "legend": True, "col": None, "lty": None, "lwd": 1.4,
          "marker": None, "alpha": 0.18, "ax": None, "figsize": None, "style": None}


def _matplotlib():
    try:
        import matplotlib
    except ImportError:
        raise ImportError('a figure needs matplotlib, which is not installed: pip install "survx[plot]" (or: pip install matplotlib)') from None
    return matplotlib


# ------------------------------------------------------------------------------------------------------------- checks of the arguments
def _limits(name, v, scale):
    if v is None:
        return None
    ok = isinstance(v, (tuple, list, np.ndarray)) and len(v) == 2 and all(isinstance(k, numbers.Real) and not isinstance(k, bool) for k in v)
    if not ok or not all(math.isfinite(k) for k in v) or not v[0] < v[1]:
        raise InvalidInputError(f"{name} must be two finite numbers, the smaller one first")
    if scale == "log" and v[0] <= 0:
        raise InvalidInputError(f"{name} must be positive on a log scale")
    return float(v[0]), float(v[1])


def _ticks(name, v):
    """Positions, or a dict from positions to their labels."""
    if v is None:
        return None
    if isinstance(v, (str, bytes, bool)) or hasattr(v, "columns"):
        raise InvalidTypeError(f"{name} must be numbers, or a dict of numbers and their labels")
    pos, lab = (list(v), [str(k) for k in v.values()]) if isinstance(v, dict) else (v, None)
    try:
        pos = [float(k) for k in pos]
    except (TypeError, ValueError):
        raise InvalidTypeError(f"{name} must be numbers, or a dict of numbers and their labels") from None
    if not all(math.isfinite(k) for k in pos):
        raise InvalidInputError(f"{name} must be finite numbers")
    return pos, lab


def _legend_options(v):
    if not isinstance(v, dict):
        return {} if v else None
    unknown = [k for k in v if k not in LEGEND_KEYS]
    if unknown:
        raise InvalidInputError(f"legend has no option {', '.join(map(repr, unknown))}; it can hold {', '.join(LEGEND_KEYS)}")
    n = v.get("ncol")
    if n is not None and not (isinstance(n, (int, np.integer)) and not isinstance(n, bool) and n >= 1):
        raise InvalidInputError("legend: ncol must be a whole number, 1 or larger")
    return dict(v)


def _per_curve(name, v, names, valid, what):
    """One value for all curves or one for each; never recycled silently."""
    if valid(v):
        return [v] * len(names)
    if isinstance(v, (str, bytes, dict)) or not hasattr(v, "__len__") or not all(valid(k) for k in v):
        raise InvalidInputError(f"{name} must be {what}, or a list with one for every curve")
    if len(v) != len(names):
        raise InvalidInputError(f"{name} has {len(v)} values and the figure has {len(names)} curve{'s' if len(names) > 1 else ''} "
                                f"({', '.join(names[:6])}{', ...' if len(names) > 6 else ''}); give one value, or one for every curve")
    return list(v)


def _is_line(v):
    if isinstance(v, str):
        return v in ("-", "--", "-.", ":", "solid", "dashed", "dashdot", "dotted", "none", "None")
    return (isinstance(v, tuple) and len(v) == 2 and isinstance(v[0], numbers.Real) and isinstance(v[1], (tuple, list)) and len(v[1]) > 0
            and all(isinstance(k, numbers.Real) and k >= 0 for k in v[1]))


def _is_marker(v):
    from matplotlib.markers import MarkerStyle
    if v is None:
        return True
    if isinstance(v, bool) or not isinstance(v, (str, int)):
        return False
    try:
        MarkerStyle(v)
    except ValueError:
        return False
    return True


def _is_size(v):
    return isinstance(v, numbers.Real) and not isinstance(v, bool) and math.isfinite(v) and v > 0


# ------------------------------------------------------------------------------------------------------------- text measured in pixels
class _Ruler:
    """Widths of texts in pixels, and lines broken to a width."""

    def __init__(self, fig):
        from matplotlib.backends.backend_agg import RendererAgg
        self.dpi = fig.dpi
        self.renderer = RendererAgg(max(1, int(fig.bbox.width)), max(1, int(fig.bbox.height)), fig.dpi)

    def points(self, p):
        return p * self.dpi / 72

    def size(self, artist):
        b = artist.get_window_extent(self.renderer)
        return b.width, b.height

    def width(self, text, font):
        return self.renderer.get_text_width_height_descent(text, font, text.count("$") >= 2)[0] if text else 0.0

    def shorten(self, text, width, font):
        """The text with its middle left out when it is wider than the width."""
        keep = len(text)
        short = text
        while self.width(short, font) > width and keep > 4:
            keep -= 1
            short = text[:keep - keep // 2].rstrip() + "\u2026" + text[len(text) - keep // 2:].lstrip()
        return short

    def wrap(self, text, width, font):
        out = []
        for line in text.split("\n"):
            now = ""
            for word in line.split(" "):
                longer = f"{now} {word}" if now else word
                if self.width(longer, font) <= width:
                    now = longer
                    continue
                if now:
                    out.append(now)
                while self.width(word, font) > width and len(word) > 1:       # one word longer than the line
                    k = len(word) - 1
                    while k > 1 and self.width(word[:k], font) > width:
                        k -= 1
                    out.append(word[:k])
                    word = word[k:]
                now = word
            out.append(now)
        return "\n".join(out)


# ------------------------------------------------------------------------------------------------------------- the returned object
class FigureResult:
    """A drawn figure: every part can still be changed with matplotlib.

    fig, ax : the matplotlib figure, and its axes (an array when there are several panels).
    lines, bands : dicts from the name of a curve to its artists. legend : the legend or None.
    texts : dict of the texts that were drawn (title, subtitle, caption, xlab, ylab).
    plot_data() : the table of the curves, for another plotting package. save(file) : writes the figure with embedded fonts.
    """

    def __init__(self, fig, ax, lines, bands, legend, texts, data):
        self.fig, self.ax, self.lines, self.bands, self.legend, self.texts, self._data = fig, ax, lines, bands, legend, texts, data

    def plot_data(self):
        """The numbers that are drawn, one row per point of a curve."""
        return self._data

    def save(self, file, dpi=300, **kwargs):
        """Writes the figure; the type follows from the name of the file (.pdf, .svg, .eps, .png, .tiff). Fonts are embedded as TrueType."""
        with _matplotlib().rc_context({"pdf.fonttype": 42, "ps.fonttype": 42}):
            self.fig.savefig(file, dpi=dpi, **kwargs)
        return self

    def __repr__(self):
        w, h = self.fig.get_size_inches()
        n = np.size(self.ax)
        return f"<figure of survx: {len(self.lines)} curve{'s' if len(self.lines) != 1 else ''}, {n} panel{'s' if n != 1 else ''}, {w:.3g} x {h:.3g} in>"


# ------------------------------------------------------------------------------------------------------------- the drawing surface
class Drawing:
    def __init__(self, options):
        self.o = options
        self.limits = {k: _limits(k + "lim", options[k + "lim"], options[k + "scale"]) for k in "xy"}
        self.ticks = {k: _ticks(k + "ticks", options[k + "ticks"]) for k in "xy"}
        self.legend_options = _legend_options(options["legend"])
        self.names, self.lines, self.bands, self.entries, self._default = [], {}, {}, {}, {}
        self.fills, self.hatch, self.marks, self.risk = {}, {}, [], None
        self.fig = self.axes = self.shape = None
        self.listed = None                                        # the curves that the legend names; None: all
        self.axis_texts = None                                    # the titles (x, y) of the axes of every panel, where they differ
        self.scale = {k: options[k + "scale"] for k in "xy"}

    # ---- what the figure states
    def texts(self, **default):
        """The texts that the package writes itself: title, subtitle, xlab, ylab, caption."""
        self._default.update(default)

    def text(self, name):
        v = self.o[name]
        if v is AUTO or v is True:
            v = self._default.get(name)
        return v if isinstance(v, str) and v else None

    def series(self, names, col=None, lty=None):
        """The names of the curves, in the order of the legend; sets colour, line type, width and marker of each. col, lty: the looks that the
        figure itself chooses (for curves in two directions, such as group and cause); without them every curve has its own."""
        self.names = [str(k) for k in names]
        n, o = len(self.names), self.o
        lines = lty or [LINES[(i % len(PALETTE) + i // len(PALETTE)) % len(LINES)] for i in range(n)]
        self.col = (col or [PALETTE[i % len(PALETTE)] for i in range(n)]) if o["col"] is None else _per_curve("col", o["col"], self.names, is_colour, "a colour")
        self.lty = lines if o["lty"] is None else _per_curve("lty", o["lty"], self.names, _is_line, "a line type of matplotlib ('-', '--', ':', '-.')")
        self.lwd = _per_curve("lwd", o["lwd"], self.names, _is_size, "a positive number")
        self.marker = _per_curve("marker", o["marker"], self.names, _is_marker, "a marker of matplotlib, or None")

    def on(self, layer):
        return bool(self.o[layer])

    # ---- the axes
    def panels(self, titles=(None,), ncol=None, xmax=1.0):
        """The axes, one for every title; made here, or those that the user gave. xmax: the end of the time axis of a figure with numbers at risk."""
        import matplotlib.pyplot as plt
        n, given = len(titles), self.o["ax"]
        self.titles = list(titles)
        if given is None:
            ncol = min(n, ncol or (n if n <= 3 else 2 if n == 4 else 3 if n <= 9 else 4))
            nrow = -(-n // ncol)
            size = self.o["figsize"]
            if size is None:
                size = (6.3 if ncol < 3 else 7.2, 4.4 if n == 1 else 2.35 * nrow + 1.3)
                if self.risk is not None:
                    size = size[0], size[1] + nrow * (0.15 * max(map(len, self.risk[0])) + 0.1)
            elif not (hasattr(size, "__len__") and len(size) == 2 and all(_is_size(k) for k in size)):
                raise InvalidInputError("figsize must be two positive numbers: width and height in inches")
            self.fig = plt.figure(figsize=tuple(size), layout="constrained")
            grid = self.fig.add_gridspec(nrow, ncol)
            self.axes = [self.fig.add_subplot(grid[i // ncol, i % ncol]) for i in range(n)]
        else:
            if self.o["figsize"] is not None:
                raise InvalidInputError("figsize belongs to a new figure; the size of a figure with a given ax is set where that figure is made")
            self.axes = [a for a in np.asarray(given, dtype=object).reshape(-1)]
            if not all(hasattr(a, "plot") and hasattr(a, "get_figure") for a in self.axes):
                raise InvalidTypeError("ax must be an axes object of matplotlib" + (f", or an array of {n} of them" if n > 1 else ""))
            if len(self.axes) != n:
                raise InvalidInputError(f"ax holds {len(self.axes)} axes and the figure has {n} panel{'s' if n > 1 else ''}")
            ncol, self.fig = n, self.axes[0].get_figure()
        self.own, self.ncol, self.xmax = given is None, ncol, xmax
        for a, t in zip(self.axes, self.titles):
            if t:
                a.set_title(t)
        return self.axes

    # ---- the layers
    def _keep(self, store, i, artist):
        store.setdefault(self.names[i], []).append(artist)
        return artist

    def line(self, ax, i, x, y, step=False, **kw):
        """The curve number i, as a line or as a right-continuous step function."""
        a, = ax.plot(x, y, color=self.col[i], linestyle=self.lty[i], linewidth=self.lwd[i], marker=self.marker[i], markersize=4,
                     drawstyle="steps-post" if step else "default", solid_capstyle="butt", **kw)
        return self._keep(self.lines, i, a)

    def step(self, ax, i, x, y, **kw):
        return self.line(ax, i, x, y, step=True, **kw)

    @staticmethod
    def _stairs(x, *ys):
        """The corners of right-continuous step functions, so that a missing value leaves out its own interval only."""
        return (np.repeat(x, 2)[1:], *(np.repeat(y, 2)[:-1] for y in ys))

    def band(self, ax, i, x, lower, upper, step=False):
        """Confidence limits of curve i as a shaded band; nothing with interval = False."""
        if self.on("interval"):
            if step:
                x, lower, upper = self._stairs(x, lower, upper)
            a = ax.fill_between(x, lower, upper, color=self.col[i], alpha=self.o["alpha"], linewidth=0, zorder=1)
            return self._keep(self.bands, i, a)

    def intervals(self, ax, i, x, y, lower, upper):
        """Estimates at a few places as points joined by a thin line, with their limits as bars; the curves stand side by side."""
        gap = self._scale_gap(x)
        x = x + (i - (len(self.names) - 1) / 2) * gap
        if self.on("interval"):
            self._keep(self.bands, i, ax.vlines(x, lower, upper, color=self.col[i], linewidth=self.lwd[i], zorder=2))
        self.marker[i] = self.marker[i] or MARKERS[i % len(MARKERS)]
        return self.line(ax, i, x, y, zorder=2.2)

    def _scale_gap(self, x):
        """The distance between the curves at one place: at most 1.5% of the axis, and less than the places are apart."""
        if len(x) < 2:
            return 0.03 * abs(float(x[0]))
        return min(0.015 * float(x[-1] - x[0]), 0.7 * min(float(b - a) for a, b in zip(x, x[1:])) / len(self.names))

    def edges(self, ax, i, x, lower, upper):
        """The limits of a second band of curve i (a simultaneous one) as thin dotted steps."""
        for y in (lower, upper):
            a, = ax.plot(x, y, color=self.col[i], linestyle=(0, (1, 1.2)), linewidth=0.9, drawstyle="steps-post", zorder=1.5)
            self._keep(self.bands, i, a)

    def area(self, ax, i, x, lower, upper, step=False):
        """The area between two curves, filled with the colour of curve i and named in the legend."""
        if step:
            x, lower, upper = self._stairs(x, lower, upper)
        a = ax.fill_between(x, lower, upper, facecolor=(*self._rgb(self.col[i]), 0.55), edgecolor=self.col[i], linewidth=0.6, zorder=1)
        self.fills.setdefault(self.names[i], []).append(a)
        return a

    def bars(self, ax, i, x, height, width=0.7, base=0.0):
        """Bars filled with the colour of series i; hatched from the second series on, so that they differ without colour too."""
        self.hatch[self.names[i]] = (None, "////", "....", "xxxx")[i % 4]
        a = ax.bar(x, height, width=width, bottom=base, facecolor=(*self._rgb(self.col[i]), 0.55), edgecolor=self.col[i], linewidth=0.8, hatch=self.hatch[self.names[i]], zorder=1)
        self.fills.setdefault(self.names[i], []).append(a)
        return a

    @staticmethod
    def _rgb(colour):
        from matplotlib.colors import to_rgb
        return to_rgb(colour)

    def points(self, ax, i, x, y, marker="+", size=4):
        """Single points on curve i, such as censored times."""
        a, = ax.plot(x, y, linestyle="none", marker=marker, markersize=size, markeredgewidth=0.7, color=self.col[i], zorder=2.5)
        return a

    def mark(self, ax, i, x, y, texts, side="right"):
        """Points on curve i with their values beside them; the texts are moved apart when the page is laid out."""
        from matplotlib.patheffects import withStroke
        self.points(ax, i, x, y, marker="o", size=3.5)
        for a, b, t in zip(x, y, texts):
            if math.isfinite(b):
                self.marks.append((ax, side, ax.annotate(t, (a, b), (0, 0), textcoords="offset points", ha="left" if side == "right" else "right", va="bottom",
                                                         color=self.col[i], fontsize=_matplotlib().rcParams["font.size"] - 2, zorder=4,
                                                         path_effects=[withStroke(linewidth=2, foreground="white")])))

    def risk_table(self, panels, title="Number at risk"):
        """Numbers at risk below the panels, to be called before panels(). panels: for every panel a list of (name of the row, function that gives the
        numbers at given times); a single row has no name."""
        self.risk = (panels, title, [])

    def reference_line(self, ax, x=None, y=None, label=None):
        """A dashed grey line at x or y, or the diagonal without both; nothing with reference = False."""
        if self.on("reference"):
            kw = dict(color=GREY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0.5)
            a = ax.axhline(y, **kw) if y is not None else ax.axvline(x, **kw) if x is not None else ax.axline((0, 0), slope=1, **kw)
            if label:
                self.entries[label] = a
            return a

    # ---- the page
    def finish(self, data):
        for ax in self.axes:
            self._axis(ax)
        n = len(self.axes)
        for i, ax in enumerate(self.axes):                       # labels at the outer panels only
            x, y = self.axis_texts[i] if self.axis_texts else ("", "")
            ax.set_xlabel((self.text("xlab") or "") if i + self.ncol >= n or not self.own else "")
            ax.set_ylabel((self.text("ylab") or "") if i % self.ncol == 0 else "")
            if x and self.o["xlab"] in (AUTO, True):
                ax.set_xlabel(x)
            if y and self.o["ylab"] in (AUTO, True):
                ax.set_ylabel(y)
        ruler = _Ruler(self.fig)
        self._risk_rows(ruler)
        drawn = self._page(ruler) if self.own else self._beside(ruler)
        for k, side in (("xlab", "xaxis"), ("ylab", "yaxis")):
            if self.text(k):
                drawn[k] = getattr(self.axes[-1 if k == "xlab" else 0], side).label
        axes = self.axes[0] if n == 1 else np.array(self.axes, dtype=object)
        return FigureResult(self.fig, axes, self.lines, self.bands, self.drawn_legend, drawn, data)

    def _axis(self, ax):
        for k in "xy":
            scale, ticks = self.scale[k], self.ticks[k]
            axis = getattr(ax, k + "axis")
            if scale == "log":
                getattr(ax, f"set_{k}scale")("log")
            elif scale == "percent":
                from matplotlib.ticker import PercentFormatter
                axis.set_major_formatter(PercentFormatter(1.0))
            if ticks is not None:
                axis.set_ticks(ticks[0], ticks[1])
                axis.set_minor_locator(_matplotlib().ticker.NullLocator())
            if self.limits[k] is not None:
                getattr(ax, f"set_{k}lim")(*self.limits[k])

    # ---- the numbers at risk
    def _risk_rows(self, ruler):
        """Writes the rows below every panel, at the ticks of its time axis."""
        if self.risk is None:
            return
        panels, title, kept = self.risk
        size = _matplotlib().rcParams["font.size"] - 1.5
        same = all([r[0] for r in p] == [r[0] for r in panels[0]] for p in panels)
        widest = self.fig.bbox.width * 0.3
        for j, (ax, rows) in enumerate(zip(self.axes, panels)):
            low, high = ax.get_xlim()
            if self.ticks["x"] is None:
                first, last = self.limits["x"] or (max(low, 0.0), self.xmax)
                at = [t for t in _core.pretty(first, last, 5 if self.ncol < 3 else 4) if low <= t <= high and (t > 0 or self.scale["x"] != "log")]
                ax.set_xticks(at)
            else:
                at = [t for t in self.ticks["x"][0] if low <= t <= high]
            below = dict(textcoords="offset points", va="top", annotation_clip=False, fontsize=size)
            head = ax.annotate(title, (0, 0), (0, 0), xycoords="axes fraction", ha="left", fontweight="bold", **below)
            cells = [[ax.annotate(f"{v:.0f}", (t, 0), (0, 0), xycoords=ax.get_xaxis_transform(), ha="center", **below) for t, v in zip(at, count(np.array(at, dtype=float)))]
                     if at else [] for _, count in rows]
            names = []
            if len(rows) > 1 and (j % self.ncol == 0 or not same):
                for name, _ in rows:
                    a = ax.annotate("", (0, 0), (0, 0), xycoords="axes fraction", ha="right", **below)
                    a.set_text(ruler.shorten(name, widest, a.get_fontproperties()))
                    names.append(a)
            kept.append((ax, at, head, cells, names))
        self._risk_place(ruler)

    def _risk_place(self, ruler):
        """Puts the rows under the title of the time axis. Returns the depth below the last panel in points."""
        depth = 0.0
        for ax, at, head, cells, names in self.risk[2]:
            box, axis = ax.get_window_extent(ruler.renderer), ax.xaxis.get_tightbbox(ruler.renderer)
            y = -(box.y0 - (axis.y0 if axis is not None else box.y0)) * 72 / ruler.dpi - 4
            line = 1.3 * head.get_fontsize()
            head.set_position((0, y))
            left = 5 + max((ruler.size(r[0])[0] * 36 / ruler.dpi for r in cells if r), default=0)
            for i, row in enumerate(cells):
                for a in row:
                    a.set_position((0, y - (i + 1) * line))
                if names:
                    names[i].set_position((-left, y - (i + 1) * line))
            depth = y - (len(cells) + 1) * line
        return depth

    def _risk_thin(self, ruler):
        """Leaves out every second time as long as the numbers of a row touch each other."""
        for k, (ax, at, head, cells, names) in enumerate(self.risk[2]):
            while len(at) > 2 and self.ticks["x"] is None:
                boxes = [[a.get_window_extent(ruler.renderer) for a in row] for row in cells]
                if all(b.x0 - a.x1 >= ruler.points(3) for row in boxes for a, b in zip(row, row[1:])):
                    break
                for row in cells:
                    for a in row[1::2]:
                        a.remove()
                at, cells = at[::2], [row[::2] for row in cells]
                ax.set_xticks(at)
            self.risk[2][k] = (ax, at, head, cells, names)

    def _spread(self, ruler):
        """Moves the texts of marked points to the nearest place where they lie on no other one and inside the panel."""
        placed = {}
        for ax, side, a in sorted(self.marks, key=lambda m: m[2].xy[1]):
            panel, others = ax.get_window_extent(ruler.renderer), placed.setdefault(ax, [])
            a.set_position((0, 0))
            box = a.get_window_extent(ruler.renderer)
            w, h, gap = box.width, box.height, ruler.points(3)
            left = box.x0 + gap if side == "right" else box.x0 - gap
            if left + w > panel.x1:
                left = box.x0 - w - gap if side == "right" else left
            if left < panel.x0:
                left = (box.x0 if side == "right" else box.x1) + gap
            best = box.y0 + gap
            for k in range(200):
                y = box.y0 + gap + (k + 1) // 2 * (1 if k % 2 else -1) * h * 0.25 - (2 * gap + h if k and not k % 2 else 0)
                if panel.y0 <= y and y + h <= panel.y1 and all(left >= o[2] or left + w <= o[0] or y >= o[3] or y + h <= o[1] for o in others):
                    best = y
                    break
            others.append((left - 2, best - 1, left + w + 2, best + h + 1))
            a.set_ha("left")
            anchor = box.x0 if side == "right" else box.x1
            a.set_position(((left - anchor) * 72 / ruler.dpi, (best - box.y0) * 72 / ruler.dpi))

    def _handles(self):
        """Key and text of every entry of the legend, in its order."""
        from matplotlib.lines import Line2D
        from matplotlib.patches import Patch
        o, names = self.legend_options, [k for k in self.names if (k in self.lines or k in self.fills) and (self.listed is None or k in self.listed)]
        labels, order = o.get("labels"), o.get("order")
        text = dict(zip(names, names))
        if isinstance(labels, dict):
            wrong = [k for k in labels if k not in names]
            if wrong:
                raise InvalidInputError(f"legend: labels names {', '.join(map(repr, wrong))}, which is no curve; the curves are {', '.join(names)}")
            text.update({k: str(v) for k, v in labels.items()})
        elif labels is not None:
            if isinstance(labels, str) or len(labels) != len(names):
                raise InvalidInputError(f"legend: labels must hold one text for each of the {len(names)} curves ({', '.join(names)}), or be a dict from names to texts")
            text = {k: str(v) for k, v in zip(names, labels)}
        if order is not None:
            if isinstance(order, str) or sorted(map(str, order)) != sorted(names):
                raise InvalidInputError(f"legend: order must hold the name of every curve once ({', '.join(names)})")
            names = [str(k) for k in order]
        at = {k: self.names.index(k) for k in names}
        keys = [Patch(facecolor=(*self._rgb(self.col[at[k]]), 0.55), edgecolor=self.col[at[k]], linewidth=0.8, hatch=self.hatch.get(k)) if k in self.fills else
                Line2D([], [], color=self.col[at[k]], linestyle=self.lty[at[k]], linewidth=o.get("lwd") or self.lwd[at[k]], marker=self.marker[at[k]],
                       markersize=4) for k in names]
        keys += [a if isinstance(a, Patch) else Line2D([], [], color=a.get_color(), linestyle=a.get_linestyle(), linewidth=a.get_linewidth()) for a in self.entries.values()]
        return keys, [text[k] for k in names] + list(self.entries)

    def _legend(self, make, ruler, width, default="below"):
        """The legend with as many columns as fit into the width; texts longer than the width are broken. None: no legend."""
        self.drawn_legend, self.place = None, None
        o = self.legend_options
        if o is None:
            return None
        keys, texts = self._handles()
        if not keys or len(keys) == 1 and not isinstance(self.o["legend"], dict):
            return None
        from matplotlib.font_manager import FontProperties
        self.place = o.get("loc", default)
        rc = _matplotlib().rcParams
        size = FontProperties(size=o.get("fontsize", rc["legend.fontsize"])).get_size_in_points()
        font = FontProperties(size=size)
        if self.place == "right":
            width = width * 0.4
        texts = [ruler.wrap(t, width - ruler.points(4.5 * size), font) for t in texts]
        kw = dict(frameon=False, title=o.get("title"), prop=font, title_fontproperties=font, handlelength=2.8, columnspacing=1.6, borderaxespad=0, borderpad=0.2)
        ncol = o.get("ncol") or (1 if self.place not in ("below", "above") else len(texts))
        while True:
            leg = make(keys, texts, ncol=ncol, **kw)
            if ncol == 1 or o.get("ncol") or ruler.size(leg)[0] <= width:
                break
            leg.remove()
            ncol -= 1
        self.drawn_legend = leg
        return leg

    def _page(self, ruler):
        """A figure of its own: title and subtitle on top, the panels, the legend, and the caption at the foot of the page."""
        fig, drawn, pt = self.fig, {}, ruler.points
        w, h = fig.bbox.width, fig.bbox.height
        width, top, foot, right = w - 2 * pt(MARGIN), h - pt(MARGIN), pt(MARGIN), w - pt(MARGIN)

        def put(name, y, va, **kw):
            t = fig.text(pt(MARGIN) / w, y / h, "", ha="left", va=va, **kw)
            t.set_text(ruler.wrap(self.text(name), SAFE * width, t.get_fontproperties()))
            drawn[name] = t
            return ruler.size(t)[1]
        base = _matplotlib().rcParams["font.size"]
        if self.text("title"):
            top -= put("title", top, "top", fontweight="bold", fontsize=base + 1) + pt(GAP * 0.7)
        if self.text("subtitle"):
            top -= put("subtitle", top, "top", fontsize=base - 1, color=NOTE) + pt(GAP)
        if self.text("caption"):
            foot += put("caption", foot, "bottom", fontsize=base - 2, color=NOTE) + pt(GAP)
        # placed by the coordinates of the figure, so that saving with bbox_inches="tight" (the default of notebooks) does not move the legend
        leg = self._legend(lambda k, t, **kw: fig.legend(k, t, loc="lower left", bbox_to_anchor=(0, 0, 1, 1), **kw), ruler, width)
        if leg is not None:
            lw, lh = ruler.size(leg)
            if self.place in OUTSIDE:
                if self.place == "right":
                    right -= lw
                    x, y = right, (top + foot - lh) / 2
                    right -= pt(GAP)
                else:
                    x = max(pt(MARGIN), (w - lw) / 2)
                    y = foot if self.place == "below" else top - lh
                    foot, top = (foot + lh + pt(GAP), top) if self.place == "below" else (foot, top - lh - pt(GAP))
                leg.set_loc((x / w, y / h))
            else:
                self._inside(leg)
        if right - pt(MARGIN) < pt(60) or top - foot < pt(60):
            raise InvalidInputError("the figure is too small for its texts: give a larger figsize, shorter texts, or leave some out (title = None, legend = False)")
        engine = fig.get_layout_engine()
        engine.set(rect=(pt(MARGIN) / w, foot / h, (right - pt(MARGIN)) / w, (top - foot) / h), w_pad=0.02, h_pad=0.02, wspace=0.03, hspace=0.04)
        engine.execute(fig)
        changed = self.risk is not None
        for ax in self.axes:                                     # labels and panel titles longer than their side of the panel
            box = ax.get_window_extent(ruler.renderer)
            for t, room in ((ax.xaxis.label, box.width), (ax.yaxis.label, box.height), (ax.title, box.width)):
                if t.get_text():
                    text = ruler.wrap(t.get_text(), room, t.get_fontproperties())
                    if text != t.get_text():
                        t.set_text(text)
                        changed = True
        if self.risk is not None:
            self._risk_thin(ruler)
            self._risk_place(ruler)
        if changed:                                              # the layout is the slowest part of a figure: again only when a text has changed
            engine.execute(fig)
        self._spread(ruler)
        return drawn

    def _inside(self, leg):
        """A place of matplotlib ('upper right', 'best', (x, y)): the legend belongs to the first panel."""
        keys, texts, title = leg.legend_handles, [t.get_text() for t in leg.get_texts()], leg.get_title().get_text()
        font, ncol = leg.prop, leg._ncols
        leg.remove()
        try:
            self.drawn_legend = self.axes[0].legend(keys, texts, loc=self.place, ncol=ncol, title=title or None, prop=font, title_fontproperties=font,
                                                    frameon=False, handlelength=2.8)
        except (ValueError, TypeError):
            raise InvalidInputError(f"legend: loc must be one of {', '.join(map(repr, OUTSIDE))}, or a place of matplotlib such as 'upper right' or (0.6, 0.8), "
                                    f"not {self.place!r}") from None

    def _beside(self, ruler):
        """Axes of the user: every text belongs to the axes, and the title and the size of the figure stay as they are. A title that the
        axes already have is replaced only by a given one."""
        drawn, first, last = {}, self.axes[0], self.axes[-1]
        width = first.get_window_extent(ruler.renderer).width
        base, up = _matplotlib().rcParams["font.size"], GAP
        multi = len(self.axes) > 1 and bool(self.titles[0])

        def put(name, ax, y, side, **kw):
            t = ax.annotate("", (0, side), (0, y), xycoords="axes fraction", textcoords="offset points", ha="left", va="bottom" if side else "top",
                            annotation_clip=False, **kw)
            t.set_text(ruler.wrap(self.text(name), SAFE * width, t.get_fontproperties()))
            drawn[name] = t
            return ruler.size(t)[1] * 72 / ruler.dpi
        taken = any(first.get_title(k) for k in ("left", "center", "right"))
        if multi:
            up += 1.6 * base
        if self.text("subtitle") and (not taken or multi or isinstance(self.o["subtitle"], str)):
            up += put("subtitle", first, up, 1, fontsize=base - 1, color=NOTE) + 2
        if self.text("title") and (not taken or multi or isinstance(self.o["title"], str)):
            if not multi:
                first.set_title("")
            put("title", first, up, 1, fontsize=base + 1, fontweight="bold")
        self.fig.draw_without_rendering()
        box, tight = last.get_window_extent(ruler.renderer), last.xaxis.get_tightbbox(ruler.renderer)
        down = -(box.y0 - (tight.y0 if tight is not None else box.y0)) * 72 / ruler.dpi - GAP
        if self.risk is not None:
            self._risk_thin(ruler)
            down = self._risk_place(ruler) - GAP
        leg = self._legend(lambda k, t, **kw: last.legend(k, t, loc="upper left", **kw), ruler, box.width)
        if leg is not None and self.place in OUTSIDE:
            from matplotlib.transforms import ScaledTranslation, blended_transform_factory
            move = lambda dx, dy: ScaledTranslation(dx / 72, dy / 72, self.fig.dpi_scale_trans)
            if self.place == "below":
                leg.set_loc("upper center")
                leg.set_bbox_to_anchor((0.5, 0), transform=last.transAxes + move(0, down))
                down -= ruler.size(leg)[1] * 72 / ruler.dpi + GAP
            elif self.place == "right":
                leg.set_loc("center left")
                leg.set_bbox_to_anchor((1, 0.5), transform=last.transAxes + move(GAP, 0))
            else:
                raise InvalidInputError("legend: loc = 'above' belongs to a new figure; on given axes use 'below', 'right' or a place of matplotlib")
        elif leg is not None:
            self._inside(leg)
        if self.text("caption"):
            put("caption", last, down, 0, fontsize=base - 2, color=NOTE)
        if self.marks:
            self.fig.draw_without_rendering()
            self._spread(ruler)
        return drawn


# ------------------------------------------------------------------------------------------------------------- the decorator
def figure(omit=(), **choices):
    """Makes a method that draws on a Drawing into a public plotting method with the common arguments.

    omit: common arguments without a meaning for this figure (they are then unknown arguments). choices: as for public().
    """
    def wrap(fn):
        own = [p for k, p in inspect.signature(fn).parameters.items()]
        self_, drawing, *own = own
        common = {k: v for k, v in COMMON.items() if k not in omit and k not in {p.name for p in own}}
        keyword = inspect.Parameter.KEYWORD_ONLY
        signature = inspect.Signature([self_, *own, *(inspect.Parameter(k, keyword, default=v) for k, v in common.items())])
        words = {k + "scale": SCALES for k in "xy" if k + "scale" in common}

        @functools.wraps(fn)
        def draw(*args, **kwargs):
            self, *args = args if args else (kwargs.pop(self_.name),)            # the fit of a method, or the first argument of a function
            mpl = _matplotlib()
            given = {k: kwargs.pop(k) for k in list(kwargs) if k in common}
            options = {**COMMON, **given}
            style = options["style"]
            if style is not None and not isinstance(style, dict):
                raise InvalidTypeError("style must be a dict of settings of matplotlib, for example {'font.size': 8}")
            known = {**STYLE, **(style or {})}
            if style and isinstance(style.get("font.size"), numbers.Real):         # the other sizes follow the basic one
                known.update({k: v * style["font.size"] / STYLE["font.size"] for k, v in STYLE.items() if k.endswith("size") and k not in style})
            wrong = [k for k in known if k not in mpl.rcParams]
            if wrong:
                raise InvalidInputError(f"style: {', '.join(map(repr, wrong))} is no setting of matplotlib (see matplotlib.rcParams)")
            alpha = options["alpha"]
            if isinstance(alpha, bool) or not (isinstance(alpha, numbers.Real) and 0 <= alpha <= 1):
                raise InvalidInputError("alpha must be a number from 0 to 1")
            d = Drawing(options)
            with mpl.rc_context():
                try:
                    mpl.rcParams.update(known)
                except ValueError as e:
                    raise InvalidInputError(f"style: {e}") from None
                try:
                    return d.finish(fn(self, d, *args, **kwargs))
                except BaseException:
                    if d.fig is not None and d.own:              # no half-drawn figure is left behind
                        import matplotlib.pyplot as plt
                        plt.close(d.fig)
                    raise
        draw.__signature__ = signature
        out = public(**words, **choices)(draw)
        out.__survx_figure__ = tuple(common)
        return out
    return wrap
