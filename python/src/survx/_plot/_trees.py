"""The figure of one tree of a forest (r/R/zzh-forest-tree.R, .rf_fig_tree). Positions: a unit is the distance between two terminal nodes; they stand in one column at the right."""
import numpy as np

from .. import _format as fmt
from .._args import _numbers
from .._errors import InvalidInputError
from ..results import Table
from ..rforest import NAMES

PARTS = ("branches", "branch labels", "nodes", "node labels", "counts", "terminal nodes", "estimate colour", "curves", "time marker", "terminal labels")
STEP, WIDTH, HEIGHT = 1.9, 1.15, 0.8
DARK, SOFT = "#333333", "#595959"


def _cut(text, n):
    text = str(text)
    return text if len(text) <= n else text[: -(-(n - 3) // 2)] + "..." + text[len(text) - (n - 3) // 2:]


def draw_tree(d, tree, max_depth, time, hide):
    from ..forest_tree import _short
    info, rep, n = tree.attrs["info"], tree.attrs.get("representative"), len(tree)
    leaf, depth, left, right, parent = tree["leaf"], tree["depth"], tree["left"] - 1, tree["right"] - 1, tree["parent"] - 1
    family, surv = info["family"], info["times"] is not None
    cut = np.zeros(n, dtype=bool) if max_depth is None else ~leaf & (depth == max_depth)
    gone = np.zeros(n, dtype=bool) if max_depth is None else depth > max_depth
    end = (leaf | cut) & ~gone
    at = 0
    if time is not None:
        if not surv:
            raise InvalidInputError("time applies to survival and competing-risks forests only")
        v = _numbers(time)
        same = np.flatnonzero(info["times"] == v[0]) if v and len(v) == 1 else ()
        if not len(same):
            raise InvalidInputError(f"time must be one of the times of the tree: {', '.join(fmt.format_real(info['times'], trim=True))}")
        at = int(same[0])
    when = fmt.format_real(info["times"][at:at + 1], trim=True)[0] if surv else None
    classes = [k for k in tree.names if k.startswith("prob.")]
    if classes:
        P = np.column_stack([tree[k] for k in classes])
        value, top = np.where(np.isnan(P).any(axis=1), np.nan, P.max(axis=1)), P.argmax(axis=1)
    else:
        value = tree[[k for k in tree.names if k.startswith("estimate")][at]]
    shown = end & leaf & np.isfinite(value)
    have = [k for k in PARTS if not (k in ("branches", "branch labels", "nodes", "node labels", "counts") and end[0]) and not (k in ("curves", "time marker") and not (surv and shown.any()))
            and not (k == "estimate colour" and not shown.any())]
    known = ["legend", *have]
    hide = [] if hide is None else [hide] if isinstance(hide, str) else list(hide) if isinstance(hide, (list, tuple)) else [None]
    if any(h not in known for h in hide):
        raise InvalidInputError(f"hide must name optional parts of this figure: {', '.join(known)}")
    on = lambda k: k in have and k not in hide

    y, under, rank = np.full(n, np.nan), np.where(leaf, 1, 0), 0
    stack = [0]
    while stack:                                                   # the ends from top to bottom, left daughters first
        h = stack.pop()
        if end[h]:
            y[h], rank = -float(rank + 1), rank + 1
        else:
            stack += [right[h], left[h]]
    for h in range(n - 1, -1, -1):                                 # daughters have larger numbers than their parent
        if not leaf[h]:
            under[h] = under[left[h]] + under[right[h]]
            if not end[h] and not gone[h]:
                y[h] = (y[left[h]] + y[right[h]]) / 2
    inner = ~end & ~gone
    x0 = (depth[inner].max() + 1 if inner.any() else 0) * STEP
    x = np.where(end, x0, depth * STEP)

    cap = "A row follows the branch whose condition it satisfies; the line width follows the share of rows. n counts the rows that estimate the node" + (
        " (the estimation sample)." if info["honest"] else " (the in-bag rows, with repeats).")
    if on("curves"):
        last = tree.attrs["curves"]["time"].max()
        kind = "Kaplan-Meier survival" if family == "survival" else f"Aalen-Johansen cumulative incidence of cause {info['cause']}"
        cap = f"The curve in each box is the node's {kind} over time (0 to {_short(last, 3)[0]}), the dotted line marks t = {when} and the colour strip gives the estimate there. " + cap
    sub = f"{NAMES[family]}, {info['splitrule']} splits"
    if rep:
        sub += f"; mean {rep['distance_name']} to the other trees {_short(rep['mean_distance'][rep['tree'] - 1], 3)[0]} (median of all trees {_short(rep['median_distance'], 3)[0]})"
    if cut.any():
        lost = np.count_nonzero(cut)
        sub += f"; {lost} subtree{'s' if lost > 1 else ''} below depth {max_depth} not drawn"
    d.texts(title=f"{'Representative tree: tree' if rep else 'Tree'} {info['tree']} of {info['ntree']}", subtitle=sub, caption=cap)
    if d.o["ax"] is None and d.o["figsize"] is None:
        d.o["figsize"] = (float(np.clip(2.6 + 0.62 * (x0 + WIDTH), 6.3, 30)), float(np.clip(1.5 + 0.62 * (rank + 0.5), 3.2, 60)))
    d.series(["estimate"])
    ax, = d.panels()
    ax.set_axis_off()
    size, rows = 7.5, tree["n"]
    out = {"part": [], "node": [], "x": [], "y": [], "label": []}

    def note(part, h, a, b, label=None):
        for k, v in zip(out, (part, h + 1, a, b, label)):
            out[k].append(v)
    text = lambda a, b, t, **kw: ax.text(a, b, t, fontsize=kw.pop("fontsize", size), clip_on=False, zorder=4, **kw)
    drawn = np.flatnonzero(~gone)
    for h in drawn[drawn > 0]:
        p, share = parent[h], rows[h] / rows[0] if rows[0] else 0.0
        if on("branches"):
            ax.plot([x[p], x[p], x[h]], [y[p], y[h], y[h]], color=SOFT, linewidth=d.lwd[0] * (0.5 if share <= 1 / 3 else 1.0 if share <= 2 / 3 else 1.7), solid_joinstyle="miter", zorder=1)
        if on("branch labels"):
            name, t = tree["variable"][p], tree["branch"][h]
            t = t[len(name) + 1:] if t.startswith(name + " ") else t
            most = int(11 * (x[h] - x[p]))                        # characters that fit on the branch
            label = t if len(t) <= most else t[:most - 3] + "..."
            text((x[p] + x[h]) / 2, y[h] + 0.06, label, ha="center", va="bottom", color=DARK, fontsize=size - 0.5)
            note("branch", h, (x[p] + x[h]) / 2, y[h], label)
    for h in np.flatnonzero(inner):
        if on("nodes"):
            ax.plot(x[h], y[h], "o", color=DARK, markersize=4, zorder=3)
        if on("node labels"):
            text(x[h] + 0.07, y[h] + 0.05, _cut(tree["variable"][h], 18), ha="left", va="bottom", fontweight="bold")
            note("node", h, x[h], y[h], tree["variable"][h])
        if on("counts"):
            text(x[h] + 0.07, y[h] - 0.05, f"n = {rows[h]:.0f}", ha="left", va="top", color=SOFT, fontsize=size - 0.5)
    if on("estimate colour"):
        from matplotlib.cm import ScalarMappable
        from matplotlib.colors import Normalize
        from ._forests import _colours
        given, scale = d.o["col"], np.asarray(value[leaf & np.isfinite(value)])
        d.o["col"] = None
        colours, norm = _colours(d), Normalize(float(scale.min()), float(scale.max()) if scale.max() > scale.min() else float(scale.min()) + 1e-9)
        d.o["col"] = given
    strip = 0.2 * HEIGHT if surv else HEIGHT                        # without curves the whole box is coloured
    if on("curves"):
        cur = tree.attrs["curves"]
        tmax, vmax = cur["time"].max(), 1.0 if family == "survival" else max(0.05, cur["value"].max())
        px, pw, ph = x0 + 0.08 * WIDTH, 0.87 * WIDTH, HEIGHT - strip - 0.14 * HEIGHT
    from matplotlib.patches import Rectangle
    for h in np.flatnonzero(end):
        if on("terminal nodes"):
            ax.add_patch(Rectangle((x0, y[h] - HEIGHT / 2), WIDTH, HEIGHT, fill=False, edgecolor=SOFT, linewidth=0.7, zorder=3))
        if shown[h] and on("estimate colour"):
            ax.add_patch(Rectangle((x0, y[h] + HEIGHT / 2 - strip), WIDTH, strip, facecolor=colours(norm(value[h])), edgecolor="none", zorder=2))
        if shown[h] and on("curves"):
            own, y0 = cur["node"] == h + 1, y[h] - HEIGHT / 2 + 0.07 * HEIGHT
            a, = ax.step(px + np.r_[0, cur["time"][own]] / tmax * pw, y0 + np.r_[1.0 if family == "survival" else 0.0, cur["value"][own]] / vmax * ph, where="post", color=d.col[0],
                         linewidth=0.7 * d.lwd[0], zorder=2.5)
            d._keep(d.lines, 0, a)
        if shown[h] and on("time marker") and on("curves"):
            m = x0 + 0.08 * WIDTH + info["times"][at] / tree.attrs["curves"]["time"].max() * 0.87 * WIDTH
            ax.plot([m, m], [y[h] - 0.43 * HEIGHT, y[h] + HEIGHT / 2 - strip - 0.07 * HEIGHT], color="#666666", linewidth=0.7, linestyle=":", zorder=2.4)
        if cut[h]:
            head = f"subtree: {under[h]} terminal nodes"
        elif not np.isfinite(value[h]):
            head = "no rows to estimate"
        elif classes:
            head = f"class {classes[top[h]][5:]} ({_short(value[h], 3)[0]})"
        else:
            head = (f"{'S' if family == 'survival' else 'CIF'}(t = {when})" if surv else "mean") + f" = {_short(value[h], 3)[0]}"
        events = f", events = {tree['events_cause' if family == 'competing' else 'events'][h]:.0f}" if surv and not cut[h] else ""
        note("terminal", h, x0, y[h], head)
        if on("terminal labels"):
            text(x0 + WIDTH + 0.08, y[h], f"{head}\nn = {rows[h]:.0f}{events}", ha="left", va="center", linespacing=1.25)
    ax.set_xlim(-0.15, x0 + WIDTH + (2.3 if on("terminal labels") else 0.1))
    ax.set_ylim(-rank - 0.6, -0.4)
    if on("estimate colour") and scale.max() > scale.min() and "legend" not in hide and d.legend_options is not None:
        bar = d.fig.colorbar(ScalarMappable(norm, colours), ax=ax, shrink=min(0.8, 2.6 / d.fig.get_size_inches()[1] + 0.15), pad=0.01, aspect=16)
        bar.set_label("proportion of the largest class" if classes else info["what"] + (f" at t = {when}" if surv else ""))
        bar.outline.set_visible(False)
    return Table({k: np.array(v, dtype=object if k in ("part", "label") else float) for k, v in out.items()})
