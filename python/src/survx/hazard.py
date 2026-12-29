"""hazard_np(): the Nelson-Aalen cumulative hazard and the kernel-smoothed hazard rate (r/R/parametric.R), with the methods of HazardFit."""
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, NoEventsError, check, warn
from ._formula import sx_groups
from ._lib import lib
from ._plot._curves import cause_texts, chosen_causes, group_names, numbers_at_risk, percent_text
from ._plot._figure import figure
from ._settings import Record
from .methods import upper_quantile
from .nonparametric import _call_text, _CurveFit
from .results import Curves, FitSummary, Table, stack

PARTS = ("hazard", "cumhaz")


def event_counts(time, status, cause, entry=None):
    """The distinct event times of a cause, its events and the numbers at risk there."""
    n = len(time)
    et, d, Y, m = np.empty(n), np.empty(n), np.empty(n), np.zeros(1, dtype=np.int32)
    check(lib.sc_event_counts(n, time, status, cause, entry, et, d, Y, m), "event counts")
    k = int(m[0])
    return et[:k].copy(), d[:k].copy(), Y[:k].copy()


def nelson_aalen(et, d, Y, zq):
    """The columns of the cumulative hazard, with limits on the log scale."""
    k = len(et)
    H, se, lower, upper = (np.empty(k) for _ in range(4))
    check(lib.sc_na_table(k, d, Y, zq, H, se, lower, upper), "Nelson-Aalen estimate")
    return {"time": et, "n.risk": Y, "n.event": d, "cumhaz": H, "se": se, "lower": lower, "upper": upper}


def kernel_end(et, Y):
    """The last event time with at least max(10, 10% of the first risk set) at risk: beyond it a smoothed hazard rests on a handful of subjects."""
    enough = np.flatnonzero(Y >= max(10.0, _ew.ew(_ew.MUL, 0.1, float(Y[0]))))
    return float(et[enough[-1]] if len(enough) else et[0])


def smoothed_hazard(et, d, Y, bw, boundary, grid, zq, conf_type="linear"):
    """The columns of the smoothed hazard on `grid` times, and the bandwidth (chosen by cross-validation without one)."""
    x = _core.seq(0, kernel_end(et, Y), grid)
    h, se, used = np.empty(grid), np.empty(grid), np.zeros(1)
    check(lib.sc_kernel_hazard(len(et), et, d, Y, -1.0 if bw is None else bw, int(boundary), grid, x, h, se, used), "hazard_np")
    if conf_type == "log":
        lower, upper = _core.log_limits(h, se, zq)
    else:                                                        # linear, cut at 0; none where the estimate is not positive
        half, none = _ew.ew(_ew.MUL, se, zq), ~(h > 0)
        lower, upper = np.array(_ew.ew(_ew.PMAX, _ew.ew(_ew.SUB, h, half), 0.0)), np.array(_ew.ew(_ew.ADD, h, half))
        lower[none] = upper[none] = math.nan
    return {"time": x, "hazard": h, "se": se, "lower": lower, "upper": upper}, float(used[0])


class HazardFit(_CurveFit):
    """The result of :func:`hazard_np`. Attributes: ``cumhaz`` (a dict with one table per group and cause: group, cause, time, n.risk, n.event, cumhaz,
    se, lower, upper), ``hazard`` (the same for the smoothed hazard: group, cause, time, hazard, se, lower, upper), ``bandwidth`` (group, cause,
    bandwidth, events, or None without a smoothed hazard), ``K`` (number of causes), ``level`` and the data (``time``, ``status``, ``group``, ``entry``)."""
    _r_class, _fn = "HazardFit", "hazard_np"
    _slots = ("settings", "model_call", "cumhaz", "hazard", "bandwidth", "K", "level", "time", "status", "group", "entry")

    def _undefined_text(self, generic):
        if generic == "predict":
            return "predict() is not defined for the result of hazard_np(); use summary(), to_frame() and plot()"
        return super()._undefined_text(generic)

    def _used(self, name):
        return self._record.args[name]

    def _method_keys(self):
        if self.bandwidth is None:
            return ["nelson1972", "aalen1978"]
        return ["nelson1972", "aalen1978", "ramlau1983", *(["muller_wang1994"] if self._used("boundary") else []),
                *(["patil1993", "hall_marron1991"] if self._used("bw") is None else [])]

    def _head(self):
        smooth = f"; kernel-smoothed hazard (Epanechnikov, {'boundary-corrected' if self._used('boundary') else 'no boundary correction'})"
        return ["Non-parametric hazard" + (" (cause-specific)" if self.K > 1 else ""),
                "  Nelson-Aalen cumulative hazard" + ("" if self.bandwidth is None else smooth)]

    def __repr__(self):
        out, b = [*self._head(), ""], self.bandwidth
        if b is None:
            out.append('  No smoothed hazard. plot(type="cumhaz") draws the cumulative hazard.')
        else:
            names = [f"{g}, cause {k}" for g, k in zip(b["group"], b["cause"])] if self.K > 1 else b["group"]
            how = "chosen by cross-validation" if self._used("bw") is None else "given (bw)"
            out += [*_render.table_lines({"": names, "events": b["events"], "bandwidth": _render.num(b["bandwidth"])}), "",
                    "  The bandwidth is the half-width of the time window over which events are averaged;",
                    f"  it was {how}. plot() draws the hazard over time."]
        return "\n".join([*out, "", *_render.method_lines(self._method_keys())])

    @public()
    def summary(self, times=None):
        """Numbers at risk and the cumulative hazard with its interval at chosen times (None: round times over the follow-up), one block per curve."""
        times, tables, ci = self._times(times), {}, f"{_render.pct(self.level)} CI"
        text = self._head()
        for name, cv in self.cumhaz.items():
            at = {k: _core.step_at(cv["time"], cv[k], times, 0) for k in ("cumhaz", "se", "lower", "upper")}
            t = tables[name] = Table({"time": times, "n.risk": self._at_risk(cv["group"][0], times), **at})
            text += ["", *([f"Curve: {name}"] if len(self.cumhaz) > 1 else []), *_render.table_lines(
                {"time": _render.trimmed(times), "at risk": t["n.risk"], "cumulative hazard": _render.num(t["cumhaz"]), ci: _render.ci_text(t["lower"], t["upper"], 3)})]
        return FitSummary(model_call=self.model_call, coefficients=self.bandwidth, tables=tables, text=text)

    def _curves(self, type):
        curves = self.hazard if type == "hazard" else self.cumhaz
        if not curves:
            raise InvalidInputError('no smoothed hazard was computed; use type="cumhaz"')
        return curves

    @public(type=PARTS)
    def to_frame(self, type="hazard"):
        """All curves in one pandas data frame: the smoothed hazard, or the cumulative hazard at the event times (``type="cumhaz"``)."""
        return stack(self._curves(type), None).to_frame()

    @figure(omit=("interval", "reference", "shade"), type=PARTS)
    def plot(self, d, type="hazard", conf_int=True, cause=None, risk_table=False, grid=False, labels=None, cause_names=None):
        """The smoothed hazard rate over time, or the cumulative hazard, one curve per group and one panel per cause.

        The axis of the hazard ends at most at four times its largest estimate, so that wide limits where few subjects are at risk do not flatten the
        curves; ``ylim`` changes it.

        Parameters
        ----------
        type : {"hazard", "cumhaz"}
            The kernel-smoothed hazard, or the Nelson-Aalen cumulative hazard as a step function.
        conf_int : bool
            Pointwise confidence intervals as shaded bands.
        cause : int, list of int or None
            The causes that are drawn; None: all.
        risk_table : bool
            Numbers at risk below the curves, at the ticks of the time axis; with delayed entry only subjects who have entered.
        grid : bool
            Light horizontal lines.
        labels : dict, list of str or None
            Names of the groups.
        cause_names : list of str, dict or None
            Names of the causes: one for every cause of the data, or a dict from the number of a cause to its name.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax`` (an array for several panels), ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        curves, causes = self._curves(type), chosen_causes(cause, self.K)
        texts, names = cause_texts(cause_names, self.K), group_names(labels, self.group.levels)
        shown = [cv for cv in curves.values() if cv["cause"][0] in causes]
        if not shown:
            raise InvalidInputError(f"nothing to plot: no curve for cause {', '.join(map(str, causes))}")
        smooth = type == "hazard"
        d.o["interval"] = conf_int
        d.texts(xlab="Time", ylab="Hazard (events per unit time)" if smooth else "Cumulative hazard",
                subtitle=("Smoothed hazard" if smooth else "Nelson-Aalen estimate of the cumulative hazard") + (f", {percent_text(self.level)} pointwise intervals" if conf_int else ""))
        d.series(names)
        end = max(float(cv["time"][-1]) for cv in shown)
        if risk_table:
            d.risk_table([[(name, numbers_at_risk(self.time[own], None if self.entry is None else self.entry[own])) for name, own in
                           ((name, self.group.codes == i) for i, name in enumerate(names))]] * len(causes))
        axes = d.panels([texts[k] for k in causes] if self.K > 1 else (None,), xmax=end)
        for ax, k in zip(axes, causes):
            own = [cv for cv in shown if cv["cause"][0] == k]
            values = np.concatenate([cv[type] for cv in own]) if own else np.zeros(1)
            high = np.concatenate([values, *([cv["upper"] for cv in own] if conf_int else [])])
            top = max(_core.reduce(_core.MAX, high[np.isfinite(high)]), 0.0)
            if smooth:
                top = min(top, _ew.ew(_ew.MUL, max(_core.reduce(_core.MAX, values), 0.0), 4.0))
            ax.set_xlim(0, 1.02 * end if end > 0 else 1)
            ax.set_ylim(0, 1.04 * top if top > 0 else 1)
            if grid:
                ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
                ax.set_axisbelow(True)
            for cv in own:
                i = self.group.levels.index(cv["group"][0])
                t, y, lower, upper = (cv[c] if smooth else np.r_[0.0, cv[c]] for c in ("time", type, "lower", "upper"))
                d.band(ax, i, t, lower, upper, step=not smooth)
                d.line(ax, i, t, y, step=not smooth)
        return stack({k: cv for k, cv in curves.items() if cv["cause"][0] in causes}, None)


@public(conf_type=("linear", "log"))
def hazard_np(formula, data, smooth=True, bw=None, boundary=True, level=0.95, grid=201, conf_type="linear"):
    """Hazard without a model: the Nelson-Aalen cumulative hazard and the kernel-smoothed hazard rate, per group and cause.

    Use it to see the shape of the hazard over time, to choose a distribution for :func:`parsurv` or :func:`csc`, or with delayed entry, which
    :func:`km` does not take. For survival probabilities use :func:`km` or :func:`aj`; for interval-censored times :func:`turnbull`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ 1"`` or ``"~ group"``; ``"Event(time, status, entry) ~ ..."`` for delayed entry. With status 1, 2, ... there is
        one set of curves per cause.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing time, status, entry or group are removed.
    smooth : bool
        Also compute the kernel-smoothed hazard rate.
    bw : float or None
        Bandwidth of the smoother in units of time; None: chosen by cross-validation, separately for every curve. A larger one gives a smoother and
        more biased curve. With ``boundary=True`` it can be at most half of the last event time of every curve.
    boundary : bool
        Boundary kernels near the two ends of follow-up; False: the plain kernel, whose estimate within one bandwidth of an end is too small.
    level : float
        Confidence level of the pointwise intervals.
    grid : int
        Number of times at which the smoothed hazard is computed (at most 1000000).
    conf_type : {"linear", "log"}
        Intervals of the smoothed hazard: h -/+ z se cut at 0, or h exp(-/+ z se / h). Those of the cumulative hazard are on the log scale.

    Returns
    -------
    HazardFit
        With ``summary(times)``, ``plot(type)`` and ``to_frame(type)``; the tables are in ``cumhaz`` and ``hazard``, the bandwidths in ``bandwidth``.

    Notes
    -----
    The kernel is that of Epanechnikov with the boundary kernels of Mueller and Wang (1994); the bandwidth is the largest local minimiser of the
    cross-validation criterion of Patil (1993). The smoothed hazard ends at the last event time with at least max(10, 10% of the first risk set) subjects at
    risk; a curve with fewer than two event times has none. Where it is not positive it has no limits, and a warning names the curves.
    Sources: ``sx_references("hazard_np")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(3)
    >>> data = {"time": 3 * r.weibull(1.5, 300), "status": np.ones(300, int), "arm": np.repeat(["A", "B"], 150)}
    >>> fit = survx.hazard_np("Event(time, status) ~ arm", data)
    >>> list(fit.hazard), len(fit.hazard["A"])
    (['A', 'B'], 201)
    >>> fit.summary(times=[1, 2]).tables["A"].names
    ['time', 'n.risk', 'cumhaz', 'se', 'lower', 'upper']
    """
    defaults = {"smooth": True, "bw": None, "boundary": True, "level": 0.95, "grid": 201, "conf_type": "linear"}
    grid, level, bw = int(grid), float(level), None if bw is None else float(bw)
    args = {"smooth": bool(smooth), "bw": bw, "boundary": bool(boundary), "level": level, "grid": grid, "conf_type": conf_type}
    f = sx_groups(formula, data, what="hazard_np()", entry_ok=True)
    K, zq = max(int(f.status.max(initial=0)), 1), upper_quantile(level)
    cumhaz, hazard, chosen = {}, {}, []
    for i, g in enumerate(map(str, f.group.levels)):
        own = f.group.codes == i
        time, status, entry = f.time[own], f.status[own], None if f.entry is None else f.entry[own]
        for k in range(1, K + 1):
            et, d, Y = event_counts(time, status, k, entry)
            if not len(et):
                continue
            key = f"{g} | cause {k}" if K > 1 else g
            label = lambda columns: Table({"group": np.full(len(columns["time"]), g, dtype=object), "cause": np.full(len(columns["time"]), k), **columns})
            cumhaz[key] = label(nelson_aalen(et, d, Y, zq))
            if not smooth or len(et) < 2 or not kernel_end(et, Y) > 0:
                continue
            last = float(et[-1])                      # the boundary kernels are defined for b <= R / 2 (Mueller & Wang 1994, sec. 2)
            if boundary and bw is not None and _ew.ew(_ew.MUL, bw, 2.0) > last:
                raise InvalidInputError("hazard_np(): bw must be at most half of the last event time with boundary=True (the boundary kernels of the two ends "
                                        f"would overlap): at most {fmt.format_real([_ew.ew(_ew.MUL, last, 0.5)], 3)[0]} for the curve '{key}'; give a smaller bw, or boundary=False")
            columns, used = smoothed_hazard(et, d, Y, bw, boundary, grid, zq, conf_type)
            hazard[key] = label(columns)
            chosen.append((g, k, used, _core.reduce(_core.SUM, d)))
    if not cumhaz:
        raise NoEventsError("hazard_np(): there are no events in the data")
    none = [k for k, h in hazard.items() if np.isnan(h["lower"]).any()]
    if none:
        warn("hazard_np(): the smoothed hazard is zero or negative at some times (no event within one bandwidth, or a boundary kernel with few events); the "
             f"confidence limits are NaN there. Curves: {', '.join(none)}")
    if conf_type == "log":
        wide = [k for k, h in hazard.items() if ((h["hazard"] > 0) & (h["upper"] > _ew.ew(_ew.MUL, h["hazard"], 100.0)) & np.isfinite(h["upper"])).any()]
        if wide:
            warn('hazard_np(): with conf_type="log" the upper limit is more than 100 times the estimate at some times (the estimate is small next to its '
                 f'standard error), so these limits say nothing; use conf_type="linear", or a larger bw. Curves: {", ".join(wide)}')
    bandwidth = None
    if chosen:
        bandwidth = Table({c: np.array(v, dtype=t) for c, t, v in zip(("group", "cause", "bandwidth", "events"), (object, np.int64, float, float), zip(*chosen))})
    record = Record("hazard_np", {"formula": formula, **args})
    return HazardFit(settings=record, _record=record, model_call=_call_text("hazard_np", formula, args, defaults), cumhaz=Curves(cumhaz, {}), hazard=Curves(hazard, {}),
                     bandwidth=bandwidth, K=K, level=level, time=f.time, status=f.status, group=f.group, entry=f.entry)
