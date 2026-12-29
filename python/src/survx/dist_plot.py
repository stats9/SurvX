"""dist_plot(): plots for choosing a distribution, and the Cox-Snell residual plot of a fitted model (r/R/diagnostics.R)."""
import numpy as np

from . import _core, _ew
from ._errors import InvalidInputError, InvalidTypeError, NoEventsError, check, warn
from ._formula import sx_groups
from ._lib import lib
from ._models import no_supermodel, single_cause
from ._plot._curves import group_names
from ._plot._figure import GREY, figure
from .cox import CoxFit
from .csc import CSCFit, ParCSCFit
from .event import timefix_values
from .hazard import event_counts
from .parametric import ParSurvFit
from .results import Table

WHAT = "dist_plot() takes a formula or a model fitted by parsurv(), cox() or csc()"
# the title of a panel, its functions of time and of the estimate (of H or of S = exp(-H)), and the titles of its axes
PANELS = (("exponential", None, "H", None, "Time", "Cumulative hazard H(t)"),
          ("Weibull", _ew.LOG, "H", _ew.LOG, "log time", "log H(t)"),
          ("log-normal", _ew.LOG, "S", _ew.QNORM_COMP, "log time", "probit(1 - S(t))"),
          ("log-logistic", _ew.LOG, "S", _ew.LOGIT_COMP, "log time", "logit(1 - S(t))"))


def _estimate(d, Y, mode):
    out = np.empty(len(d))
    check(lib.sc_np_curve_inc(len(d), d, Y, mode, out), "Nelson-Aalen estimate")
    return out


def _curves(formula, data, cause):
    """The Nelson-Aalen estimate H and S = exp(-H) of every group; a group with fewer than two event times has no curve."""
    f = sx_groups(formula, data, what="dist_plot()", entry_ok=True)
    K = int(f.status.max(initial=0))
    if K == 0:
        raise NoEventsError("dist_plot(): there are no events in the data")
    if cause > K:
        raise InvalidInputError(f"dist_plot(): the data have no event of cause {cause}; the largest cause is {K}")
    out, none = {}, []
    for i, g in enumerate(map(str, f.group.levels)):
        own = f.group.codes == i
        et, d, Y = event_counts(f.time[own], f.status[own], cause, None if f.entry is None else f.entry[own])
        if len(et) < 2:
            none.append(g)
        else:
            out[g] = {"time": et, "H": _estimate(d, Y, 0), "S": _estimate(d, Y, 1)}
    if not out:
        n = len(f.group.levels)
        raise InvalidInputError("dist_plot(): no group has events at two different times, so there is no curve" +
                                (f"; the right-hand side of the formula makes {n} groups, is it a continuous variable?" if n > 10 else ""))
    if none:
        warn("dist_plot(): groups with events at fewer than two different times are left out: " + ", ".join(none[:10]) +
             (f" and {len(none) - 10} more" if len(none) > 10 else ""))
    return out


def _residual_curve(x, cause):
    """The Nelson-Aalen estimate of the Cox-Snell residuals with the event indicators of the model; with delayed entry a residual is the cumulative hazard
    from the entry to the end of follow-up, a censored unit exponential time as well."""
    no_supermodel(x, "dist_plot()")
    if isinstance(x, (CSCFit, ParCSCFit)):
        if cause > x.K:
            raise InvalidInputError(f"dist_plot(): cause must be one of 1 to {x.K}")
        r, status = x.residuals("coxsnell")[f"cause{cause}"], (x.status == cause).astype(np.int32)
    elif isinstance(x, (CoxFit, ParSurvFit)):
        single_cause(cause)
        r, status = x.residuals("coxsnell"), x.status
    else:
        raise InvalidTypeError(WHAT)
    r, _ = timefix_values(np.array(r, dtype=np.float64))                # residuals that differ by rounding error are tied (ADR-039)
    et, d, Y = event_counts(r, status, 1)
    return et, _estimate(d, Y, 0)


@figure(omit=("interval", "shade"))
def dist_plot(x, d, data=None, cause=1, grid=False, labels=None):
    """Plots for choosing a distribution, and for checking a fitted model.

    With a formula: the Nelson-Aalen estimate of the cumulative hazard, transformed so that a distribution is a straight line, in four panels: exponential,
    Weibull, log-normal and log-logistic. With a fitted model: the Cox-Snell residual plot, whose curve follows the diagonal when the model fits.

    Use it to choose the distribution of :func:`parsurv`, or of :func:`csc` with a parametric baseline, before fitting, and to check the overall fit of a
    model afterwards. :func:`hazard_plot` compares fitted and non-parametric curves directly.

    Parameters
    ----------
    x : str, CoxFit, ParSurvFit, CSCFit or ParCSCFit
        A formula ``"Event(time, status) ~ 1"`` or ``"~ group"`` (``"Event(time, status, entry) ~ ..."`` for delayed entry), or a model.
    data : data frame or dict of columns
        With a formula only; a model is checked on the data of its fit.
    cause : int
        The cause of competing risks data (cause-specific hazard), or of a model of :func:`csc`.
    grid : bool
        Light grid lines.
    labels : dict, list of str or None
        Names of the groups in the legend. No effect with a model.
    reference : bool
        The diagonal of the residual plot. No effect with a formula.
    title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
        As for the figure of :func:`km`. With a formula xlab, ylab, xlim, ylim and the ticks apply to every panel, and xscale and yscale are refused: the
        axes are transformed already.

    Returns
    -------
    FigureResult
        With ``fig``, ``ax`` (an array of four panels for a formula), ``lines``, ``legend``, ``texts``, ``save(file)`` and ``plot_data()``: the columns
        group, time, H and S = exp(-H) for a formula, residual and cumhaz for a model.

    Notes
    -----
    The panels show H(t) against t (exponential: a line through the origin), log H(t) against log t (Weibull: the slope is the shape; parallel lines of groups
    mean proportional hazards), the normal quantile of 1 - S(t) against log t (log-normal) and the logit of 1 - S(t) against log t (log-logistic; parallel lines
    mean proportional odds). Look for the panel in which the curves are closest to straight lines; the last steps rest on few subjects.

    Cox-Snell residuals behave like a censored sample from the unit exponential distribution when the model fits; a curve that bends away from the diagonal shows
    lack of fit, usually in the tail first. With delayed entry a residual is the cumulative hazard from the entry to the end of follow-up. Case weights enter
    through the fit; the Nelson-Aalen estimate of the residuals counts every subject once, and residuals that differ by rounding
    error only are tied. A group with events at fewer than two different times has no
    curve and is left out with a warning. Models for interval-censored times have no such residuals. Sources: ``sx_references("dist_plot")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(5)
    >>> data = {"time": 3 * r.weibull(1.5, 300), "status": np.ones(300, int), "arm": np.repeat(["A", "B"], 150)}
    >>> figure = survx.dist_plot("Event(time, status) ~ arm", data)                       # doctest: +SKIP
    >>> figure = survx.dist_plot(survx.parsurv("Event(time, status) ~ arm", data))        # doctest: +SKIP
    >>> figure.save("residuals.pdf")                                                     # doctest: +SKIP
    """
    cause = int(cause)

    def light(ax):
        if grid:
            ax.grid(color="#E6E6E6", linewidth=0.6)
            ax.set_axisbelow(True)
    if isinstance(x, str):
        if data is None:
            raise InvalidInputError("dist_plot(): a formula needs data")
        if d.o["xscale"] is not None or d.o["yscale"] is not None:
            raise InvalidInputError("dist_plot(): xscale and yscale do not apply to a formula: the axes of its panels are transformed already")
        curves = _curves(x, data, cause)
        d.texts(subtitle="Nelson-Aalen estimate of the cumulative hazard, transformed so that the chosen distribution is a straight line")
        d.series(group_names(labels, list(curves)))
        d.axis_texts = [p[4:] for p in PANELS]
        for ax, (_, of_time, column, of_value, _, _) in zip(d.panels([f"{p[0]}: straight line?" for p in PANELS]), PANELS):
            light(ax)
            for i, cv in enumerate(curves.values()):
                t, y = (v if f is None else np.asarray(_ew.ew(f, v)) for f, v in ((of_time, cv["time"]), (of_value, cv[column])))
                ok = np.isfinite(t) & np.isfinite(y)
                d.step(ax, i, t[ok], y[ok])
            if of_time is None:                                  # the line of the exponential distribution goes through the origin
                ax.set_xlim(left=0)
                ax.set_ylim(bottom=0)
        return Table({"group": np.repeat(np.array(list(curves), dtype=object), [len(c["time"]) for c in curves.values()]),
                      **{k: np.concatenate([c[k] for c in curves.values()]) for k in ("time", "H", "S")}})
    if data is not None and isinstance(x, (CoxFit, ParSurvFit, CSCFit, ParCSCFit)):
        raise InvalidInputError("dist_plot(): data is used with a formula only; a fitted model is checked on the data of its fit")
    r, H = _residual_curve(x, cause)
    d.texts(subtitle="Nelson-Aalen cumulative hazard of the Cox-Snell residuals; close to the line if the model fits",
            xlab="Cox-Snell residual", ylab="Cumulative hazard of the residuals")
    d.series(["residuals"])
    ax, = d.panels()
    light(ax)
    d.step(ax, 0, r, H)
    top = max(_core.reduce(_core.MAX, r), _core.reduce(_core.MAX, H))
    if d.on("reference"):                                        # as points, so that it is right on log axes as well
        far, low = _ew.ew(_ew.MUL, 1.03, top), min(_core.reduce(_core.MIN, r), _core.reduce(_core.MIN, H))
        line = np.r_[0.0, far] if d.scale["x"] != "log" and d.scale["y"] != "log" else _core.seq(low, far, 400)
        ax.plot(line, line, color=GREY, linewidth=0.8, linestyle=(0, (4, 3)), zorder=0.5)
    far = _ew.ew(_ew.MUL, 1.03, top)
    if d.scale["x"] != "log":
        ax.set_xlim(0, far)
    if d.scale["y"] != "log":
        ax.set_ylim(0, far)
    return Table({"residual": r, "cumhaz": H})
