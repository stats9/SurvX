"""The figures of estimated curves: survival (km) and cumulative incidence (aj, and later the models of cif_plot())."""
import math

import numpy as np

from .. import _core, _ew
from .. import _format as fmt
from .._errors import InvalidInputError, InvalidTypeError
from ._figure import PALETTE, LINES


def group_names(labels, groups):
    """The names of the curves: those of the groups, or the texts given by the user."""
    if labels is None:
        return [str(g) for g in groups]
    if isinstance(labels, dict):
        wrong = [k for k in labels if str(k) not in map(str, groups)]
        if wrong:
            raise InvalidInputError(f"labels names {', '.join(map(repr, wrong))}, which is no group; the groups are {', '.join(map(str, groups))}")
        out = {str(k): str(v) for k, v in labels.items()}
        out = [out.get(str(g), str(g)) for g in groups]
    else:
        out = [labels] if isinstance(labels, str) else [str(k) for k in labels]
        if len(out) != len(groups):
            raise InvalidInputError(f"labels must have {len(groups)} elements")
    if len(set(out)) < len(out):
        raise InvalidInputError("labels must differ from each other")
    return out


def mark_values(times):
    """mark_times: None, or finite, non-negative times."""
    if times is None:
        return None
    if isinstance(times, (str, bytes, dict, bool)):
        raise InvalidTypeError("mark_times must be None or finite, non-negative times")
    try:
        if np.asarray(times).dtype.kind == "b":
            raise TypeError
        out = np.atleast_1d(np.asarray(times, dtype=np.float64))
    except (TypeError, ValueError):
        raise InvalidTypeError("mark_times must be None or finite, non-negative times") from None
    if out.ndim != 1 or not np.isfinite(out).all() or (out < 0).any():
        raise InvalidInputError("mark_times must be None or finite, non-negative times")
    return np.unique(out) if len(out) else None


def value_texts(v, percent):
    return [f"{x:.1f}%" for x in np.atleast_1d(_ew.ew(_ew.MUL, v, 100))] if percent else [f"{x:.3f}" for x in v]


def percent_text(level):
    return fmt.format_real([_ew.ew(_ew.MUL, level, 100)], trim=True)[0] + "%"


def axes_of_time(d, ax, xmax, top, percent, grid):
    """The time axis from 0, the axis of probabilities from 0 to `top`."""
    ax.set_xlim(0, 1.02 * xmax)
    ax.set_ylim(0, top)
    if percent and d.scale["y"] is None:
        d.scale["y"] = "percent"
    if grid:
        ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
        ax.set_axisbelow(True)


def mark_lines(ax, marks):
    for t in marks:
        ax.axvline(t, color="#A0A0A0", linewidth=0.7, linestyle=(0, (1, 2)), zorder=0.5)


def band_text(b):
    """The words of a subtitle for the simultaneous band of a fit, or nothing."""
    return f"; dotted: {percent_text(b['level'])} simultaneous band ({'equal precision' if b['type'] == 'ep' else 'Hall-Wellner'})" if b else ""


def draw_km(d, fit, conf_int, risk_table, band, mark_times, percent, grid, median, censor_marks, labels):
    names = group_names(labels, fit.curves)
    marks = mark_values(mark_times)
    if conf_int is not None and not isinstance(conf_int, (bool, np.bool_)):
        raise InvalidTypeError("conf_int must be True, False or None")
    interval = len(names) == 1 if conf_int is None else conf_int
    d.o["interval"] = interval
    simultaneous = fit.curves.attrs.get("band") if band else None
    d.texts(xlab="Time", ylab="Survival probability",
            subtitle="Kaplan-Meier estimate of the survival probability" + (f", {percent_text(fit.level)} pointwise intervals" if interval else "") + band_text(simultaneous))
    d.series(names)
    xmax = _core.reduce(_core.MAX, fit.time)
    if risk_table:
        d.risk_table([[(name, lambda at, g=g: fit._at_risk(g, at, True)) for name, g in zip(names, fit.curves)]])
    ax, = d.panels(xmax=xmax)
    axes_of_time(d, ax, xmax, 1.02, percent, grid)
    for i, cv in enumerate(fit.curves.values()):
        own = fit.group.codes == i                               # the tables hold the event times; a curve ends at the last observed time
        last = _core.reduce(_core.MAX, fit.time[own])
        end = [] if len(cv) and cv["time"][-1] >= last else [last]
        t = np.r_[0.0, cv["time"], end]
        s, lower, upper = (np.r_[v, v[-1:]] if end else v for v in (np.r_[1.0, cv[k]] for k in ("surv", "lower", "upper")))
        d.band(ax, i, t, lower, upper, step=True)
        if simultaneous and np.isfinite(cv["band.lower"]).any():
            d.edges(ax, i, t, *(_core.step_at(cv["time"], cv[k], t, math.nan) for k in ("band.lower", "band.upper")))
        d.step(ax, i, t, s)
        censored = np.unique(fit.time[own & (fit.status == 0)])
        if censor_marks and len(censored):
            d.points(ax, i, censored, _core.step_at(cv["time"], cv["surv"], censored, 1.0))
        m = fit.counts["median"][i]
        if median and math.isfinite(m):
            ax.plot([0, m, m], [0.5, 0.5, 0], color=d.col[i], linewidth=0.8, linestyle=(0, (1, 1.5)), zorder=0.8)
        if marks is not None:
            seen = marks[marks <= last]
            v = _core.step_at(cv["time"], cv["surv"], seen, 1.0)
            d.mark(ax, i, seen, v, value_texts(v, percent))
    if marks is not None:
        mark_lines(ax, marks)


def numbers_at_risk(time, entry=None):
    """The numbers written under a figure, as a function of the times: subjects who have entered and are still followed; the number at time 0 is that of
    the subjects who are followed from 0 on."""
    def count(at):
        at = np.atleast_1d(np.asarray(at, dtype=float))
        n = _core.n_at_risk(time, at)
        return n if entry is None else np.atleast_1d(_ew.ew(_ew.SUB, n, _core.n_at_risk(entry, np.where(at == 0, np.nextafter(0, 1), at))))
    return count


def chosen_causes(cause, K):
    """cause = of a figure or a table of curves: None (all causes), a number or several."""
    causes = list(range(1, K + 1)) if cause is None else [int(k) for k in np.atleast_1d(cause)]
    if any(not 1 <= k <= K for k in causes) or len(set(causes)) < len(causes):
        raise InvalidInputError(f"cause must be a whole number from 1 to {K} (the event types of the model)")
    return causes


def _different(texts):
    if len(set(texts.values())) < len(texts):
        raise InvalidInputError("cause_names must differ from each other")
    return texts


def cause_texts(cause_names, K):
    """The name of every cause, by its number."""
    texts = {k: f"Cause {k}" for k in range(1, K + 1)}
    if isinstance(cause_names, dict):
        if not set(cause_names) <= set(texts):
            raise InvalidInputError(f"cause_names must be a dict from the numbers of the causes (1 to {K}) to their names")
        return _different(texts | {k: str(v) for k, v in cause_names.items()})
    if cause_names is None:
        return texts
    given = [cause_names] if isinstance(cause_names, str) else list(cause_names)
    if len(given) != K or any(v is None for v in given):
        raise InvalidInputError(f"cause_names must be None or one name for each cause ({K}), without missing values")
    return _different(dict(zip(texts, map(str, given))))


def marked_rows(curves, causes, marks, value):
    """The incidence at the marked times: value(i, k) gives that of curve number i and cause k at `marks`."""
    cells = [(g, k, np.asarray(value(i, k), dtype=np.float64)) for i, g in enumerate(curves) for k in causes]
    n = len(marks)
    return {"curve": np.array([g for g, _, _ in cells for _ in range(n)], dtype=object), "cause": np.array([k for _, k, _ in cells for _ in range(n)]),
            "time": np.tile(marks, len(cells)), "cif": np.concatenate([v for _, _, v in cells]) if cells else np.empty(0)}


def grid_step(time, status, tmax):
    """The times at which step curves are drawn: every event time, at most about 600 (.grid_step of r/R/cif.R)."""
    g = np.unique(np.r_[0.0, time[status > 0], tmax])
    if len(g) > 600:
        g = np.unique(np.r_[0.0, _core.quantile(g, _core.seq(0, 1, 600), 1), tmax])
    return g


def draw_cif(d, table, groups, causes, cause_names, layout, conf_int, band, marks, percent, grid, risk, xmax, every=True, marked=None):
    """Curves of the cumulative incidence (.cif_base of r/R/cif.R). table: the columns of cif_data() and `curve`; groups: the names of the curves;
    risk: None, or a list of (name, function) as for Drawing.risk_table(); every: all causes of the data are drawn;
    marked: the columns curve, cause, time and cif at the times `marks`, computed at these times and not read from the drawn points."""
    d.o["interval"] = conf_int
    several = layout == "overlay" and len(causes) > 1
    if layout == "stacked":
        d.series(cause_names)
    elif several and len(groups) == 1:
        d.series(cause_names)
    elif several:
        d.series([f"{g}, {k}" for g in groups for k in cause_names], col=[PALETTE[i % len(PALETTE)] for i in range(len(groups)) for _ in causes],
                 lty=[LINES[j % len(LINES)] for _ in groups for j in range(len(causes))])
    else:
        d.series(groups)
    titles = cause_names if layout == "panels" else [None] if layout == "overlay" else groups if len(groups) > 1 else [None]
    if risk is not None:
        own = {name: [(name, count)] for name, count in risk}
        d.risk_table([own.get(g, risk) for g in groups] if layout == "stacked" else [risk] * len(titles))
    axes = d.panels(titles, xmax=xmax)
    row = lambda g, k: np.flatnonzero((table["curve"] == g) & (table["cause"] == k))
    if layout == "stacked":
        return _stacked(d, axes, table, groups, causes, percent, grid, xmax, row, every)
    simultaneous = band and "band.upper" in table
    for ax, own in zip(axes, [[k] for k in causes] if layout == "panels" else [causes]):
        inside = np.isin(table["cause"], own)
        high = [table["cif"][inside]] + ([table["upper"][inside]] if conf_int else []) + ([table["band.upper"][inside]] if simultaneous else [])
        top = _core.reduce(_core.MAX, np.concatenate(high), na_rm=True)
        axes_of_time(d, ax, xmax, min(1.02, max(0.05, 1.06 * top)), percent, grid)
        for q, g in enumerate(groups):
            for j, k in enumerate(own):
                at = row(g, k)
                if not len(at):
                    continue
                i = (q * len(causes) + j if len(groups) > 1 else j) if several else q
                t, F, step = table["time"][at], table["cif"][at], bool(table["step"][at[0]])
                if np.isfinite(table["lower"][at]).any():
                    d.band(ax, i, t, table["lower"][at], table["upper"][at], step=step)
                if simultaneous and np.isfinite(table["band.lower"][at]).any():
                    d.edges(ax, i, t, table["band.lower"][at], table["band.upper"][at])
                d.line(ax, i, t, F, step=step)
                if marks is not None:
                    own_marks = (marked["curve"] == g) & (marked["cause"] == k) & (marked["time"] >= t[0]) & (marked["time"] <= t[-1])
                    seen, v = marked["time"][own_marks], marked["cif"][own_marks]
                    d.mark(ax, i, seen, v, value_texts(v, percent), side="left")
        if marks is not None:
            mark_lines(ax, marks)


def _stacked(d, axes, table, groups, causes, percent, grid, xmax, row, every):
    from matplotlib.patches import Patch
    above = []
    for ax, g in zip(axes, groups):
        t = np.unique(table["time"][np.isin(table["curve"], [g])])
        axes_of_time(d, ax, xmax, 1.0, percent, grid)
        low, step, total = np.zeros(len(t)), True, np.zeros(len(t))
        for i, k in enumerate(causes):
            at = row(g, k)
            if not len(at):
                continue
            step = bool(table["step"][at[0]])
            F = _core.step_at(table["time"][at], table["cif"][at], t, 0.0)
            total, high = _ew.ew(_ew.ADD, total, F), _ew.ew(_ew.PMIN, _ew.ew(_ew.ADD, low, F), 1.0)
            d.area(ax, i, t, low, high, step=step)
            low = high
        over = np.flatnonzero(total > 1 + 1e-9)
        if len(over):
            above.append(f"t = {fmt.format_real([t[over[0]]], digits=3, trim=True)[0]}" + (f" ({g})" if len(groups) > 1 else ""))
    if above:                                                 # possible for models of the causes that were fitted separately
        d.texts(caption=f"The cumulative incidences of the causes add up to more than 1 from {', '.join(above)}; they are drawn up to 1.")
    d.entries["No event yet" if every else "No event of these causes"] = Patch(facecolor="white", edgecolor="#7F7F7F", linewidth=0.8)
