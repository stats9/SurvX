"""The figures of the forests (r/R/zzh-forest-plot.R). Every figure is first described (layers, texts, groups, panels) and then drawn by draw(). A layer that has a name can be left out."""
import numpy as np

from .. import _core, _ew
from .. import _format as fmt
from .. import _render
from .._errors import InvalidInputError, InvalidTypeError, NoEventsError, SurvXError
from ..results import Table
from ._curves import percent_text
from ._figure import AUTO, GREY, MARKERS, PALETTE

ACCENT = "accent"                                                  # the first colour of the figure, which the user can change
INTERVALS, REFERENCES = ("interval", "band"), ("reference", "threshold")


class Layer:
    """type: line, step, point, ribbon, vbar, hbar, stem, hline, vline, diagonal, rug, text, tile. data: columns x, y, lower, upper, and for tiles x, xend, y, yend, value; a layer with
    groups has the column group; panel: the panel of every row."""

    def __init__(self, type, name=None, colour=None, alpha=1.0, size=1.0, line="-", **data):
        self.type, self.name, self.colour, self.alpha, self.size, self.line = type, name, colour, alpha, size, line
        n = max(np.size(v) for v in data.values())
        self.data = {k: np.array([v] * n, dtype=object if isinstance(v, str) else float) if np.ndim(v) == 0 else np.asarray(v) for k, v in data.items()}
        self.n = n

    def of(self, panel):
        """The rows of a panel, by group."""
        at = self.data["panel"] == panel if "panel" in self.data else np.ones(self.n, dtype=bool)
        if "group" not in self.data:
            yield None, {k: v[at] for k, v in self.data.items()}
            return
        for g in dict.fromkeys(self.data["group"][at].tolist()):
            own = at & (self.data["group"] == g)
            yield g, {k: v[own] for k, v in self.data.items()}


class Figure:
    def __init__(self, layers, title, subtitle, xlab, ylab, caption=None, groups=(), panels=("",), xat=None, yat=None, common=False, key=None):
        self.layers, self.texts = layers, dict(title=title, subtitle=subtitle, xlab=xlab, ylab=ylab, caption=caption)
        self.groups, self.panels, self.xat, self.yat, self.common, self.key = list(groups), list(panels), xat, yat, common, key


def _hidden(figure, hide):
    if hide is None:
        return ()
    hide = [hide] if isinstance(hide, str) else list(hide) if isinstance(hide, (list, tuple)) else [None]
    known = ["legend", *dict.fromkeys(k.name for k in figure.layers if k.name)]
    if any(h not in known for h in hide):
        raise InvalidInputError(f"hide must name optional parts of this figure: {', '.join(known)}")
    return hide


def _colours(d):
    """The colours of a heat map: those of the user as a scale (a name of matplotlib, or at least two colours), else viridis."""
    from matplotlib import colormaps
    from matplotlib.colors import LinearSegmentedColormap
    col = d.o["col"]
    d.o["col"] = None
    if col is None:
        return colormaps["viridis"]
    if isinstance(col, str) and col in colormaps:
        return colormaps[col]
    if isinstance(col, str) or len(col) < 2:
        raise InvalidInputError("col of a heat map must be the name of a colour map of matplotlib, or two or more colours")
    try:
        return LinearSegmentedColormap.from_list("survx", list(col))
    except ValueError:
        raise InvalidInputError("col of a heat map must be the name of a colour map of matplotlib, or two or more colours") from None


def draw(d, figure, hide=None):
    """Draws the description; returns the table of everything that is drawn."""
    hide = _hidden(figure, hide)
    layers = [k for k in figure.layers if k.name not in hide and not (k.name in INTERVALS and not d.on("interval")) and not (k.name in REFERENCES and not d.on("reference"))]
    if "legend" in hide:
        d.legend_options = None
    d.texts(**figure.texts)
    tiles = [k for k in layers if k.type == "tile"]
    if tiles:
        colours = _colours(d)
    if d.o["ax"] is None and d.o["figsize"] is None and figure.yat is not None:
        rows = -(-len(figure.panels) // (len(figure.panels) if len(figure.panels) <= 3 else 2))
        d.o["figsize"] = (6.3 if len(figure.panels) < 3 else 7.2, max(3.2, 1.6 + rows * (0.5 + (0.2 if not tiles else 0.4) * len(figure.yat[0]))))
    elif d.o["ax"] is None and d.o["figsize"] is None and tiles and len(figure.panels) == 1:
        d.o["figsize"] = (5.6, 5.2)
    lines = any(k.type in ("line", "step") and "group" in k.data for k in layers)
    d.series(figure.groups or [figure.texts["title"]])
    if figure.groups and not lines:                                # points only: the legend shows their markers
        d.marker = [m or MARKERS[i % len(MARKERS)] for i, m in enumerate(d.marker)]
        d.lty = ["none"] * len(d.names)
    axes = d.panels([p or None for p in figure.panels])
    if tiles:
        every = np.concatenate([k.data["value"] for k in tiles])
        low, high = (float(f(every[np.isfinite(every)])) if np.isfinite(every).any() else float(i) for i, f in enumerate((np.min, np.max)))
    for ax, panel in zip(axes, figure.panels):
        for layer in layers:
            for group, e in layer.of(panel):
                if len(next(iter(e.values()))):
                    _layer(d, ax, layer, group, e, (colours, low, high) if tiles else None)
        for at, axis, own in ((figure.xat, ax.xaxis, "x"), (figure.yat, ax.yaxis, "y")):
            if at is not None and d.ticks[own] is None:
                size = 28 if own == "y" else max(8, 60 // (len(at[1]) * d.ncol))
                axis.set_ticks(at[0], [_wrapped(str(k), size) for k in at[1]])
                getattr(ax, f"set_{own}lim")(at[0][0] - 0.5, at[0][-1] + 0.5)
        if tiles:
            for side in ("top", "right"):
                ax.spines[side].set_visible(True)
            for own, a in (("x", figure.xat), ("y", figure.yat)):
                if a is None:
                    getattr(ax, f"set_{own}lim")(min(k.data[own].min() for k in tiles), max(k.data[own + "end"].max() for k in tiles))
    if figure.common:
        for own in "xy":
            ends = [getattr(ax, f"get_{own}lim")() for ax in axes]
            for ax in axes:
                getattr(ax, f"set_{own}lim")(min(e[0] for e in ends), max(e[1] for e in ends))
    if tiles and "legend" not in hide and d.legend_options is not None:
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize
        bar = d.fig.colorbar(ScalarMappable(Normalize(low, high), colours), ax=axes, shrink=0.8, pad=0.02)
        bar.set_label(figure.key)
        bar.outline.set_visible(False)
    return _drawn(layers)


def _wrapped(text, size):
    import textwrap
    return "\n".join(textwrap.wrap(text, size)) or text


def _layer(d, ax, layer, group, e, scale):
    i = d.names.index(group) if group in d.names else 0
    own = group in d.names and layer.colour is None
    colour = d.col[i] if own or layer.colour == ACCENT or layer.colour is None else layer.colour
    lwd, kw = d.lwd[i] * layer.size, dict(color=colour, alpha=layer.alpha)
    kind = layer.type
    if kind in ("line", "step"):
        a, = ax.plot(e["x"], e["y"], linestyle=d.lty[i] if own else layer.line, linewidth=lwd, marker=d.marker[i] if own else None, markersize=4,
                     drawstyle="steps-post" if kind == "step" else "default", solid_capstyle="butt", zorder=2, **kw)
        if own or layer.colour == ACCENT:
            d._keep(d.lines, i, a)
    elif kind == "point":
        a, = ax.plot(e["x"], e["y"], linestyle="none", marker=d.marker[i] or "o", markersize=4.2 * layer.size, markeredgewidth=0, zorder=2.5, **kw)
        d._keep(d.lines, i, a)
    elif kind == "ribbon":
        d._keep(d.bands, i, ax.fill_between(*d._stairs(e["x"], e["lower"], e["upper"]), color=colour, alpha=d.o["alpha"], linewidth=0, zorder=1))
    elif kind == "vbar":
        d._keep(d.bands, i, ax.vlines(e["x"], e["lower"], e["upper"], linewidth=lwd, zorder=2, **kw))
    elif kind == "hbar":
        d._keep(d.bands, i, ax.hlines(e["y"], e["lower"], e["upper"], linewidth=lwd, zorder=2, **kw))
    elif kind == "stem":
        ax.hlines(e["y"], 0, e["x"], linewidth=0.9, zorder=1, **kw)
    elif kind == "curves":                                         # x: the grid; y: one row per curve
        from matplotlib.collections import LineCollection
        ax.add_collection(LineCollection([np.column_stack([e["x"][e["curve"] == k], e["y"][e["curve"] == k]]) for k in np.unique(e["curve"])], linewidths=0.6, zorder=1, colors=[colour], alpha=layer.alpha))
        ax.autoscale_view()
    elif kind in ("hline", "vline"):
        for v in e["y" if kind == "hline" else "x"]:
            (ax.axhline if kind == "hline" else ax.axvline)(v, color=layer.colour or GREY, linewidth=0.8 if layer.colour is None else 1.2, linestyle=(0, (4, 3)) if layer.line == "--" else (0, (1, 1.5)), zorder=0.5)
    elif kind == "diagonal":
        ax.plot(e["x"], e["x"], color=GREY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0.5)
    elif kind == "rug":
        ax.plot(e["x"], np.full(len(e["x"]), 0.012), linestyle="none", marker="|", markersize=5, markeredgewidth=0.6, transform=ax.get_xaxis_transform(), zorder=0.8, **kw)
    elif kind == "label":                                          # names beside points; moved apart when the page is laid out
        from matplotlib.patheffects import withStroke
        for x, y, t in zip(e["x"], e["y"], e["label"]):
            d.marks.append((ax, "right", ax.annotate(t, (x, y), (0, 0), textcoords="offset points", ha="left", va="bottom", color=GREY, fontsize=7, zorder=4,
                                                     path_effects=[withStroke(linewidth=2, foreground="white")])))
    elif kind == "count":                                          # numbers in the cells of a heat map, readable on every colour
        colours, low, high = scale
        for x, y, v, t in zip(e["x"], e["y"], e["value"], e["label"]):
            r, g, b, _ = colours((v - low) / (high - low) if high > low else 0.5)
            ax.annotate(t, (x, y), ha="center", va="center", color="black" if 0.3 * r + 0.59 * g + 0.11 * b > 0.5 else "white", fontweight="bold", zorder=3)
    elif kind == "tile":
        from matplotlib.colors import Normalize
        colours, low, high = scale
        x, y = np.unique(np.r_[e["x"], e["xend"]]), np.unique(np.r_[e["y"], e["yend"]])
        cells = np.full((len(y) - 1, len(x) - 1), np.nan)
        cells[np.searchsorted(y, e["y"]), np.searchsorted(x, e["x"])] = e["value"]
        ax.pcolormesh(x, y, cells, cmap=colours, norm=Normalize(low, high), rasterized=cells.size > 5000, zorder=0.5)


def _drawn(layers):
    """Everything that is drawn as one table: a row per point, bar, cell or label."""
    keys = [k for k in ("panel", "group", "x", "xend", "y", "yend", "lower", "upper", "value", "label") if any(k in v.data for v in layers)]
    text = ("panel", "group", "label")
    out = {"layer": np.concatenate([np.array([v.name or v.type] * v.n, dtype=object) for v in layers] or [np.empty(0, dtype=object)])}
    for k in keys:
        out[k] = np.concatenate([np.asarray(v.data[k], dtype=object if k in text else float) if k in v.data else np.array([None if k in text else np.nan] * v.n, dtype=object if k in text else float)
                                 for v in layers])
    return Table(out)


# ---------------------------------------------------------------------------------------------- pieces
def _edges(v):
    """The borders of cells around increasing positions."""
    v = np.asarray(v, dtype=float)
    if len(v) == 1:
        return _ew.ew(_ew.ADD, np.repeat(v, 2), np.array([-0.5, 0.5]))
    mid = _ew.ew(_ew.MUL, _ew.ew(_ew.ADD, v[:-1], v[1:]), 0.5)
    return np.r_[_ew.ew(_ew.SUB, _ew.ew(_ew.MUL, v[0], 2), mid[0]), mid, _ew.ew(_ew.SUB, _ew.ew(_ew.MUL, v[-1], 2), mid[-1])]


def _tile(x, y, value, **more):
    """value: cells with x in the rows and y in the columns."""
    ex, ey = _edges(x), _edges(y)
    nx, ny = len(ex) - 1, len(ey) - 1
    return Layer("tile", x=np.tile(ex[:-1], ny), xend=np.tile(ex[1:], ny), y=np.repeat(ey[:-1], nx), yend=np.repeat(ey[1:], nx), value=np.asarray(value).T.reshape(-1), **more)


def _positions(values, factor):
    return np.arange(1.0, len(values) + 1) if factor else np.asarray(values, dtype=float)


def _need_events(f, what):
    if f.family not in ("survival", "competing"):
        raise InvalidInputError(f'plot(what="{what}") needs a survival or competing-risks forest')


def _need_oob(f, what):
    if f.settings["sample"] == "none" or f.family == "unsupervised":
        raise InvalidInputError(f'plot(what="{what}") needs out-of-bag predictions')


def _cause(f, cause):
    from ..rforest import count
    if f.family != "competing":
        if cause is not None and cause != 1:
            raise InvalidInputError("the forest has one event type")
        return 1
    cause = 1 if cause is None else count(cause, "cause")
    if cause > f.ncause:
        raise InvalidInputError(f"cause must be between 1 and {f.ncause}")
    return cause


def _time(f, times):
    from .._args import _numbers
    from ..forest_tools import median_time
    if times is None:
        return median_time(f)
    t = _numbers(times)
    if not t or len(t) != 1 or not t[0] > 0:
        raise InvalidInputError("times must be one positive time for this figure")
    return t[0]


def _risk(f, times, cause):
    """The out-of-bag risk of the cause by each time."""
    return (f.predict(type="risk", times=times) if f.family == "survival" else f.predict(type="cif", times=times, cause=cause)).values


def _event(f, cause):
    return f"cumulative incidence of cause {cause}" if f.family == "competing" else "risk of the event"


def _score_groups(score, G):
    """Groups of equal size of a score (1: lowest)."""
    g = np.ones(len(score), dtype=int)
    for b in _core.quantile(score, _core.seq(0, 1, G + 1))[1:-1]:
        g += score > b
    return g


def _observed(f, rows, cause, zq):
    """The Aalen-Johansen estimate of the cause among the rows; None without an event."""
    from ..nonparametric import _aj_curve
    if not (f.status[rows] > 0).any():
        return None
    K = int(f.status[rows].max())
    t = _aj_curve(f.Y[rows, 2].copy() if f.Y.shape[1] > 2 else None, f.time[rows], f.status[rows], K, "greenwood", zq)
    if cause > K:
        zero = np.zeros(len(t))
        return t["time"], zero, zero
    return t["time"], t[f"cif.{cause}"], t[f"se.{cause}"]


def _means(x, g):
    lv, code = np.unique(g, return_inverse=True)
    return lv, _core.group_means(x, code.astype(np.int32), len(lv))


# ---------------------------------------------------------------------------------------------- the figures
def error_figure(f):
    from ..rforest import NAMES, error_path
    _need_oob(f, "error")
    n, e, names = error_path(f)
    k = len(names)
    panel = np.repeat(np.array(names, dtype=object), len(n))
    return Figure([Layer("hline", "reference", line=":", y=e[-1], panel=np.array(names, dtype=object)), Layer("line", colour=ACCENT, x=np.tile(n, k).astype(float), y=e.T.reshape(-1), panel=panel)],
                  "Out-of-bag error", f"{NAMES[f.family]} of {f.ntree} trees, {f.splitrule} splits", "number of trees", "out-of-bag error",
                  "Each row is predicted only by the trees that did not use it. A curve that is still falling calls for more trees; the dotted line is the error of the whole forest.", panels=names)


HOW = dict(permute="permutation", random="random daughter", anti="opposite daughter", conditional="conditional permutation", split="total split statistic", holdout="holdout")


def importance_figure(imp, most=30):
    info, outcomes = imp.attrs["info"], list(dict.fromkeys(imp["outcome"].tolist()))
    first = imp["outcome"] == outcomes[0]
    value = imp["importance"][first]
    names = imp["variable"][first][np.argsort(-value, kind="stable")][:most][::-1].tolist()
    use = np.array([v in names for v in imp["variable"]])
    x, y, panel = imp["importance"][use], np.array([names.index(v) + 1.0 for v in imp["variable"][use]]), imp["outcome"][use]
    layers = [Layer("vline", "reference", line="--", x=np.zeros(len(outcomes)), panel=np.array(outcomes, dtype=object)), Layer("stem", "stem", colour="#B3B3B3", x=x, y=y, panel=panel)]
    if "se" in imp:
        layers.append(Layer("hbar", "interval", colour=ACCENT, alpha=0.5, size=2, y=y, lower=imp["lower"][use], upper=imp["upper"][use], panel=panel))
    layers.append(Layer("point", colour=ACCENT, size=1.1, x=x, y=y, panel=panel))
    split = info["type"] == "split"
    return Figure(layers, "Variable importance", f"{HOW[info['type']]} importance" + (f", {percent_text(info['level'])} intervals ({info['se'].replace('_', '-')})" if info["se"] != "none" else ""),
                  "split statistic per tree" if split else "increase of the out-of-bag error", "",
                  "Larger values: the covariate splits more strongly. Split statistics favour covariates with many values." if split else
                  "A covariate at or below zero does not help the forest predict. Importance says nothing about the direction of an effect (see the partial dependence).",
                  panels=outcomes, yat=(np.arange(1, len(names) + 1), names))


def depth_figure(md, most=30):
    at = np.argsort(md["depth"], kind="stable")[:most][::-1]
    x, y, chosen, threshold = md["depth"][at], np.arange(1.0, len(at) + 1), md["selected"][at], md.attrs["threshold"]
    group = np.where(chosen, "selected", "not selected").astype(object)
    return Figure([Layer("vline", "threshold", line="--", x=np.array([threshold])), Layer("stem", "stem", colour="#BFBFBF", x=x, y=y), Layer("point", size=1.2, x=x, y=y, group=group)],
                  "Minimal depth", f"threshold {fmt.format_real([threshold], 3)[0]} (dashed): the mean depth of a covariate without effect", "mean depth of the first split (0 = root)", "",
                  "Covariates that split close to the root matter most; those left of the dashed line are selected (Ishwaran et al. 2010).", groups=("selected", "not selected"),
                  yat=(np.arange(1, len(at) + 1), md["variable"][at].tolist()))


def map_figure(imp, md):
    outcomes = list(dict.fromkeys(imp["outcome"].tolist()))
    at = np.array([md["variable"].tolist().index(v) for v in imp["variable"]])
    x, y, both = md["depth"][at], imp["importance"], md["selected"][at] & (imp["importance"] > 0)
    each, threshold = np.array(outcomes, dtype=object), md.attrs["threshold"]
    return Figure([Layer("hline", "reference", line=":", y=np.zeros(len(each)), panel=each), Layer("vline", "threshold", line="--", x=np.full(len(each), threshold), panel=each),
                   Layer("point", size=1.2, x=x, y=y, panel=imp["outcome"], group=np.where(both, "supported by both", "not by both").astype(object)),
                   Layer("label", "annotate", x=x, y=y, label=imp["variable"], panel=imp["outcome"])],
                  "Importance and minimal depth", "two independent views of what the forest relies on", "minimal depth (smaller: nearer the root)", "increase of the out-of-bag error",
                  "Upper left: covariates that lower the error and split early. High depth with high importance points to an effect that works through interactions; low depth with no importance often "
                  "means a covariate with many values or one correlated with a stronger one.", groups=("supported by both", "not by both"), panels=outcomes)


def curves_figure(f, newdata, rows, cause, level, conf):
    import warnings

    from ..rforest import NAMES
    _need_events(f, "curves")
    cause = _cause(f, cause)
    m = f.n if newdata is None else len(f._new_x(newdata))
    if rows is not None:
        if rows.max() >= m:
            raise InvalidInputError(f"rows must be row numbers of the {'training data' if newdata is None else 'new data'}, from 0 to {m - 1}")
    if newdata is None:
        _need_oob(f, "curves")
        if rows is None:
            r = _risk(f, _time(f, None), cause)[:, 0]
            o = np.array([i for i in np.argsort(r, kind="stable") if not np.isnan(r[i])])
            rows = o[np.unique([max(1, round(len(o) * 0.1)), round(len(o) * 0.5), round(len(o) * 0.9)]) - 1]
            names = [f"{k} risk (row {i})" for k, i in zip(("low", "middle", "high"), rows)]
        else:
            names = [f"row {i}" for i in rows]
    else:
        rows = np.arange(min(6, m)) if rows is None else rows
        names = [f"row {i}" for i in rows]
    if len(rows) > 8:
        raise InvalidInputError("at most 8 curves in one figure")
    if len(set(names)) < len(names):
        raise InvalidInputError("rows holds a row twice")
    se, surv, note = conf and f.ntree >= 50, f.family == "survival", ""
    with warnings.catch_warnings(record=True) as told:
        warnings.simplefilter("always")
        p = f.predict(newdata, type="survival" if surv else "cif", cause=None if surv else cause, se_fit=se, level=level)
    if any("standard errors are not available" in str(w.message) for w in told):
        note = " Some points have no interval: too few trees for a standard error there."
    flat, t = lambda M: M.values[rows].reshape(-1), f.grid
    x, group = np.tile(t, len(rows)), np.repeat(np.array(names, dtype=object), len(t))
    layers = [Layer("ribbon", "band", x=x, lower=flat(p["lower"]), upper=flat(p["upper"]), group=group)] if se else []
    return Figure([*layers, Layer("step", x=x, y=flat(p["fit"] if se else p), group=group)], "Predicted survival" if surv else f"Predicted cumulative incidence, cause {cause}",
                  NAMES[f.family] + (", out-of-bag predictions" if newdata is None else "") + (f", pointwise {percent_text(level)} intervals" if se else ""), "time",
                  "survival probability" if surv else "cumulative incidence",
                  "The bands show the sampling variation of the forest (infinitesimal jackknife); they are not prediction intervals for an individual event time." + note if se else None, groups=names)


def partial_figure(pd):
    if pd.surface is not None:
        return _joint_figure(pd)
    x, name, out = _positions(pd.x, pd.factor), pd.variable[0], pd.outcomes
    names = [f"t = {k}" for k in out] if pd.times is not None and len(out) > 1 else out
    panels = names if pd.ice is not None and len(out) > 1 else [""]
    alone = panels == [""]
    group = np.repeat(np.array(names, dtype=object), len(x))
    layers = []
    if pd.ice is not None:
        k, n, g = pd.ice.shape
        layers.append(Layer("curves", "ice", colour="#7F7F7F", alpha=0.3, x=np.tile(x, k * n), y=pd.ice.reshape(-1), curve=np.repeat(np.arange(k * n), g),
                            panel=np.repeat(np.array([""] * k if alone else names, dtype=object), n * g)))
    if not pd.factor:
        seen = pd.observed[~np.isnan(pd.observed)]
        layers.append(Layer("rug", "rug", colour="#4D4D4D", alpha=0.4, x=np.tile(seen, len(panels)), panel=np.repeat(np.array(panels, dtype=object), len(seen))))
    layers.append(Layer("point" if pd.factor else "line", size=1.6 if pd.factor else 1.4, x=np.tile(x, len(out)), y=pd.average.T.reshape(-1), group=group,
                        panel=np.array([""] * len(group), dtype=object) if alone else group))
    return Figure(layers, f"Partial dependence on {name}", pd.ylab + (f" at time {', '.join(out)}" if pd.times is not None else ""), name, pd.ylab,
                  f"Thick: average prediction over the rows with {name} set to the value on the axis." + (" Thin: one row each; curves that are not parallel indicate interactions." if pd.ice is not None else "")
                  + ("" if pd.factor else " The marks at the bottom are the observed values: little support there, little trust in the curve."),
                  groups=names, panels=panels, xat=(x, list(pd.x)) if pd.factor else None)


def _joint_figure(pd):
    x, y, out = _positions(pd.x, pd.factor), _positions(pd.y, pd.factor2), pd.outcomes
    panels = list(out) if len(out) > 1 else [""]
    layers = [_tile(x, y, pd.surface[:, :, k], panel=p) for k, p in enumerate(panels)]
    return Figure(layers, f"Joint partial dependence on {pd.variable[0]} and {pd.variable[1]}", pd.ylab + (f" at time {', '.join(out)}" if pd.times is not None else ""), *pd.variable,
                  "Colour: average prediction with both covariates set to the values of the cell. Bands that change direction across the other covariate indicate an interaction.", panels=panels,
                  xat=(x, list(pd.x)) if pd.factor else None, yat=(y, list(pd.y)) if pd.factor2 else None, key="value")


def surface_figure(f, variable, cause, most=40):
    from ..forest_tools import partial_dependence
    _need_events(f, "surface")
    cause = _cause(f, cause)
    if not isinstance(variable, str) and len(variable) != 1:
        raise InvalidInputError('what="surface" takes one variable')
    times = f.grid if len(f.grid) <= most else np.unique(_core.quantile(f.grid, _core.seq(0, 1, most), 1))
    crisk = f.family == "competing"
    pd = partial_dependence(f, variable, times=times, cause=cause if crisk else None, type="survival" if crisk else "risk")
    x, name = _positions(pd.x, pd.factor), pd.variable[0]
    return Figure([_tile(pd.times, x, pd.average.T)], f"{f'Cumulative incidence of cause {cause}' if crisk else 'Risk of the event'} over time and {name}", "partial dependence of the forest", "time", name,
                  "Read a row to follow one value of the covariate over time and a column to compare values at one time. A contrast that appears or vanishes with time indicates a time-varying effect.",
                  yat=(x, list(pd.x)) if pd.factor else None, key="risk")


def calibration_figure(f, times, cause, groups, level):
    from ..methods import upper_quantile
    _need_oob(f, "calibration")
    if f.family == "classification":
        return _class_calibration(f, groups)
    _need_events(f, "calibration")
    cause, t = _cause(f, cause), _time(f, times)
    risk, zq = _risk(f, t, cause)[:, 0], upper_quantile(level)
    rows = np.flatnonzero(~np.isnan(risk))
    g, x, y, low, high = _score_groups(risk[rows], groups), [], [], [], []
    for k in np.unique(g):
        r = rows[g == k]
        o = _observed(f, r, cause, zq)
        F, se = (0.0, 0.0) if o is None else (float(_core.step_at(o[0], v, t)[0]) for v in o[1:])
        a, b = _core.cif_interval(np.array([F]), np.array([se]), zq)
        for store, v in zip((x, y, low, high), (_core.reduce(_core.MEAN, risk[r]), F, a[0], b[0])):
            store.append(float(v))
    x, y, low, high = map(np.array, (x, y, low, high))
    ok, top = np.isfinite(low) & np.isfinite(high), float(np.r_[x, y].max())
    return Figure([Layer("diagonal", "reference", x=np.array([0, top])), Layer("vbar", "interval", colour=ACCENT, alpha=0.6, size=1.2, x=x[ok], lower=low[ok], upper=high[ok]),
                   Layer("line", "line", colour=ACCENT, alpha=0.6, x=x, y=y), Layer("point", colour=ACCENT, size=1.4, x=x, y=y), Layer("rug", "rug", colour="#4D4D4D", alpha=0.3, x=risk[rows])],
                  "Calibration of the out-of-bag predictions", f"{_event(f, cause)} by time {fmt.format_real([t])[0]}, {groups} groups of predicted risk", "mean predicted risk",
                  "observed (Aalen-Johansen)",
                  f"Points on the dashed line: predicted and observed agree. Above it the forest predicts too little, below it too much. Bars: {percent_text(level)} intervals of the observed value.")


def _class_calibration(f, groups):
    lv, x, y, panel = f.ylevels[0], [], [], []
    names = [f"class {k}" for k in lv]
    use = [1] if len(lv) == 2 else range(len(lv))
    for k in use:
        ok = ~np.isnan(f.oob[:, k])
        p = f.oob[ok, k]
        g = _score_groups(p, groups)
        a, b = _means(p, g)[1], _means((f.Y[ok, 0] == k).astype(float), g)[1]
        x, y, panel = [*x, *a], [*y, *b], [*panel, *[names[k]] * len(a)]
    x, y, panel, own = np.array(x), np.array(y), np.array(panel, dtype=object), [names[k] for k in use]
    return Figure([Layer("diagonal", "reference", x=np.tile([0.0, 1.0], len(own)), panel=np.repeat(np.array(own, dtype=object), 2)), Layer("line", "line", colour=ACCENT, alpha=0.6, x=x, y=y, panel=panel),
                   Layer("point", colour=ACCENT, size=1.4, x=x, y=y, panel=panel)],
                  "Calibration of the out-of-bag probabilities", f"{groups} groups of predicted probability", "mean predicted probability", "observed share",
                  "Points on the dashed line: of the rows given probability p, a share p belongs to the class.", panels=own)


def groups_figure(f, times, cause, groups, level):
    from ..methods import upper_quantile
    _need_oob(f, "groups")
    _need_events(f, "groups")
    cause, t, zq = _cause(f, cause), _time(f, times), upper_quantile(level)
    risk = _risk(f, t, cause)[:, 0]
    rows = np.flatnonzero(~np.isnan(risk))
    g = _score_groups(risk[rows], groups)
    names = {2: ["low predicted risk", "high predicted risk"], 3: ["low predicted risk", "middle", "high predicted risk"]}.get(groups) or [
        f"risk group {k}" + (" (lowest)" if k == 1 else " (highest)" if k == groups else "") for k in range(1, groups + 1)]
    parts = {k: [] for k in ("x", "y", "lower", "upper", "group")}
    for k in np.unique(g):
        o = _observed(f, rows[g == k], cause, zq)
        if o is not None:
            low, high = _core.cif_interval(o[1], o[2], zq)
            for name, v in zip(parts, (o[0], o[1], np.where(np.isnan(low), o[1], low), np.where(np.isnan(high), o[1], high))):
                parts[name].append(np.r_[0.0, v])
            parts["group"].append(np.array([names[k - 1]] * (len(o[0]) + 1), dtype=object))
    d = {k: np.concatenate(v) for k, v in parts.items()}
    crisk = f.family == "competing"
    return Figure([Layer("ribbon", "band", **{k: d[k] for k in ("x", "lower", "upper", "group")}), Layer("step", **{k: d[k] for k in ("x", "y", "group")}), Layer("vline", "reference", line=":", x=np.array([t]))],
                  "Observed outcome by predicted risk", f"groups of the out-of-bag {_event(f, cause)} by time {fmt.format_real([t])[0]} (dotted)", "time",
                  f"observed cumulative incidence of cause {cause}" if crisk else "observed risk (1 - Kaplan-Meier)",
                  "Curves that separate clearly: the forest tells high from low risk in rows it did not learn from. Overlapping or crossing curves: little discrimination.", groups=names)


def performance_figure(f, cause, most=30):
    from ..scan import _measures
    _need_oob(f, "performance")
    _need_events(f, "performance")
    cause = _cause(f, cause)
    own = f.time[f.status == cause]
    if not len(own):
        raise NoEventsError(f"no event of cause {cause}")
    t = np.unique(_core.quantile(own, _core.seq(0.05, 0.9, most), 1))
    risk = _risk(f, t, cause)
    ok = ~np.isnan(risk[:, 0])
    brier, null, auc = _measures(f.time[ok], f.status[ok], np.ascontiguousarray(risk[ok]), t, cause)
    names, panels = ("forest", "no covariates"), ["Brier score (smaller is better)", "AUC (larger is better)"]
    n = len(t)
    return Figure([Layer("hline", "reference", line="--", y=np.array([0.5]), panel=np.array(panels[1:], dtype=object)),
                   Layer("line", x=np.tile(t, 3), y=np.r_[brier, null, auc], group=np.repeat(np.array(["forest", "no covariates", "forest"], dtype=object), n),
                         panel=np.repeat(np.array([panels[0], *panels], dtype=object), n))],
                  "Out-of-bag prediction performance over time", f"{_event(f, cause)}; inverse probability of censoring weights", "horizon", "",
                  "The distance between the two Brier curves is what the covariates add at that horizon. An AUC of 0.5 (dashed) is no discrimination.", groups=names, panels=panels)


STATES = ("event of interest by the horizon", "competing event by the horizon", "censored before the horizon", "event-free at the horizon")


def risk_figure(f, times, cause):
    _need_oob(f, "risk")
    _need_events(f, "risk")
    cause, t = _cause(f, cause), _time(f, times)
    risk = _risk(f, t, cause)[:, 0]
    o = np.array([i for i in np.argsort(risk, kind="stable") if not np.isnan(risk[i])])
    by = f.time <= t
    state = np.where(~by, 3, np.where(f.status == cause, 0, np.where(f.status > 0, 1, 2)))[o]
    x, panel = np.arange(1.0, len(o) + 1), np.array(STATES, dtype=object)[state]
    return Figure([Layer("point", colour=ACCENT, size=0.7, x=x, y=risk[o], panel=panel), Layer("rug", "rug", colour=ACCENT, alpha=0.5, x=x, panel=panel)],
                  "Predicted risk of every row", f"out-of-bag {_event(f, cause)} by time {fmt.format_real([t])[0]}, rows in increasing order", "row (ordered by predicted risk)", "predicted risk",
                  "One panel per observed status, rows at the same positions. A forest that separates well puts the events of interest toward the right and the event-free rows toward the left. Rows censored "
                  "before the horizon have an unknown status there.", panels=[k for i, k in enumerate(STATES) if (state == i).any()], common=True)


def observed_figure(f):
    _need_oob(f, "observed")
    if f.family not in ("regression", "pseudo"):
        raise InvalidInputError('what="observed" is for regression forests')
    h = f.Y.shape[1]
    names = np.array(f.ynames if h > 1 else [""], dtype=object)
    x, y, panel = f.oob.T.reshape(-1), f.Y.T.reshape(-1), np.repeat(names, len(f.Y))
    ok = ~np.isnan(x)
    ends = np.array([min(x[ok].min(), y[ok].min()), max(x[ok].max(), y[ok].max())])
    return Figure([Layer("diagonal", "reference", x=np.tile(ends, h), panel=np.repeat(names, 2)), Layer("point", colour=ACCENT, size=0.75, alpha=0.6, x=x[ok], y=y[ok], panel=panel[ok])],
                  "Observed against out-of-bag prediction", f"mean squared error {', '.join(fmt.format_real(f.error.values, 3))}", "out-of-bag prediction", "pseudo-value" if h > 1 else f.ynames[0],
                  "Points scattered evenly around the dashed line: no systematic error. A forest pulls extreme values toward the mean.", panels=names.tolist())


def confusion_figure(f):
    _need_oob(f, "confusion")
    if f.family not in ("classification", "ordinal"):
        raise InvalidInputError('what="confusion" is for classification and ordinal forests')
    lv, hat, seen = f.ylevels[0], f.predict(type="class"), f.Y[:, 0].astype(int)
    k = len(lv)
    tab = np.array([[np.count_nonzero((seen == i) & (hat == p)) for p in lv] for i in range(k)], dtype=float)
    share = np.array([_ew.ew(_ew.DIV, row, max(_core.reduce(_core.SUM, row), 1.0)) for row in tab])
    at = np.arange(1.0, k + 1)
    return Figure([_tile(at, at, share.T), Layer("count", "annotate", x=np.tile(at, k), y=np.repeat(at, k), value=share.reshape(-1), label=np.array([f"{v:.0f}" for v in tab.reshape(-1)], dtype=object))],
                  "Out-of-bag confusion matrix", "counts; colour: share of the observed class", "predicted class", "observed class", "The diagonal holds the rows predicted correctly.",
                  xat=(at, lv), yat=(at, lv), key="share")


def proximity_figure(f, most=400):
    from .._errors import check
    from .._lib import lib
    from ..forest_tools import proximity
    classes = f.family in ("classification", "ordinal")
    if f.family != "unsupervised" and not classes:
        _need_oob(f, "proximity")
    P = proximity(f)
    n = len(P)
    if f.family == "unsupervised":
        o = np.empty(n, dtype=np.int32)
        check(lib.sc_rf_linkage_order(n, _ew.ew(_ew.COMPLEMENT, P.reshape(-1)), o), "the order of the rows")
        how = "rows ordered by average-linkage clustering of the proximities"
    else:
        key = _risk(f, _time(f, None), 1)[:, 0] if f.family in ("survival", "competing") else f.Y[:, 0] if classes else f.oob[:, 0]
        o, how = np.argsort(key, kind="stable"), "rows ordered by observed class" if classes else "rows ordered by out-of-bag prediction"
    if n > most:
        o = o[np.unique(_ew.ew(_ew.ROUND, _core.seq(1, n, most))).astype(int) - 1]
    at = np.arange(1.0, len(o) + 1)
    return Figure([_tile(at, at, P[np.ix_(o, o)])], "Proximity of the rows", how, "row", "row", "Blocks of high proximity are rows that the trees often put in the same terminal node.", key="proximity")


def forest_figure(f, what, variable, times, cause, newdata, rows, groups, level, conf, ice, importance):
    """The description of a figure of a forest."""
    from ..forest_tools import SurvXImportance, min_depth, partial_dependence
    from ..forest_tools import importance as compute
    from ..rforest import count
    none = f.family == "unsupervised"
    what = what or ("proximity" if none else "error")
    if cause is not None:
        _cause(f, cause)
    if groups is not None:
        groups = count(groups, "groups", 2)
    if variable is not None:
        own = [variable] if isinstance(variable, str) else variable if isinstance(variable, (list, tuple)) else []
        if len(own) not in (1, 2) or any(v not in f.covariates for v in own):
            raise InvalidInputError(f"variable must be one or two of: {', '.join(f.covariates)}")
    if rows is not None:
        rows = np.atleast_1d(np.asarray(rows))
        if rows.ndim != 1 or rows.dtype.kind not in "iu" or not len(rows) or rows.min() < 0:
            raise InvalidInputError("rows must be row numbers, 0 for the first row")
    if none and what != "proximity":
        raise InvalidInputError('an unsupervised forest has one figure: what="proximity"')
    if importance is not None and not isinstance(importance, SurvXImportance):
        raise InvalidTypeError("importance must be a result of importance()")

    def covariate():
        if variable is not None:
            return variable
        md = min_depth(f)
        return str(md["variable"][np.argsort(md["depth"], kind="stable")[0]])
    if what in ("importance", "map"):
        imp = compute(f) if importance is None else importance
        return importance_figure(imp) if what == "importance" else map_figure(imp, min_depth(f))
    if what == "partial":
        v = covariate()
        return partial_figure(partial_dependence(f, v, times=times, cause=cause, type="risk" if f.family == "survival" else "survival", ice=ice and (isinstance(v, str) or len(v) == 1)))
    return {"error": lambda: error_figure(f), "depth": lambda: depth_figure(min_depth(f)), "surface": lambda: surface_figure(f, covariate(), cause),
            "curves": lambda: curves_figure(f, newdata, rows, cause, level, conf), "calibration": lambda: calibration_figure(f, times, cause, 10 if groups is None else groups, level),
            "groups": lambda: groups_figure(f, times, cause, 3 if groups is None else groups, level), "performance": lambda: performance_figure(f, cause),
            "risk": lambda: risk_figure(f, times, cause), "observed": lambda: observed_figure(f), "confusion": lambda: confusion_figure(f), "proximity": lambda: proximity_figure(f)}[what]()
