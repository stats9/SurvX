"""hazard_plot(): fitted parametric curves with the non-parametric estimate of the same data (r/R/parametric.R)."""
from collections.abc import Mapping

import numpy as np

from . import _core, _ew
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._lib import lib
from ._models import newdata_labels, single_cause
from ._plot._curves import cause_texts, chosen_causes, group_names, percent_text
from ._plot._figure import figure
from .csc import ParCSCFit
from .hazard import event_counts, kernel_end, nelson_aalen, smoothed_hazard
from .methods import upper_quantile
from .parametric import LABELS, Design, ParSurvFit, n_strata_columns, stratum_columns
from .results import Table

WHAT = "models fitted by parsurv() or csc() with a parametric baseline"
QUANTITY = {"hazard": ("Hazard", "Hazard (events per unit time)"), "cumhaz": ("Cumulative hazard", "Cumulative hazard"), "survival": ("Survival", "Event-free probability")}
REFERENCE, TURNBULL = "non-parametric (all subjects)", "Turnbull NPMLE (all subjects)"


def _name(m):
    if isinstance(m, ParCSCFit):
        return "/".join(dict.fromkeys(LABELS[k] for k in m.dist)) + " cause-specific"
    return f"{LABELS[m.dist]} {m.scale}"


def _models(x):
    """The models by name: the names given, or that of the distribution, with its number where two are alike."""
    if isinstance(x, Mapping):
        names, models = [str(k) for k in x], list(x.values())
    elif isinstance(x, (list, tuple)):
        names, models = [""] * len(x), list(x)
    else:
        names, models = [""], [x]
    if not models or not all(isinstance(m, (ParSurvFit, ParCSCFit)) for m in models):
        raise InvalidTypeError(f"hazard_plot() takes {WHAT}, one or a dict or list of several")
    if len({k for k in names if k}) < sum(map(bool, names)):
        raise InvalidInputError("hazard_plot(): the names of the models must differ from each other")
    full = [k or _name(m) for k, m in zip(names, models)]
    return {f"{v} (model {i})" if not k and full.count(v) > 1 else v: m for i, (k, v, m) in enumerate(zip(names, full, models), 1)}


def _outcome(m, type):
    """The times and events that a model was fitted to."""
    if getattr(m, "interval", None) is not None:
        return [m.interval["left"], m.interval["right"]]
    return [m.time, m.status > 0 if type == "survival" else m.status, *([] if m.entry is None else [m.entry])]


def _check_models(models, type, reference):
    kinds = {k: m.K if isinstance(m, ParCSCFit) else 0 for k, m in models.items()}
    if type != "survival" and len(set(kinds.values())) > 1:
        text = ", ".join(f"'{k}': {f'{v} causes' if v else 'one event type'}" for k, v in kinds.items())
        raise InvalidInputError(f'hazard_plot(): the models have different event types ({text}); draw their hazards in separate figures, or use type="survival"')
    (name, first), *others = models.items()
    if reference:
        want = _outcome(first, type)
        same = lambda m: len(got := _outcome(m, type)) == len(want) and all(np.array_equal(a, b) for a, b in zip(got, want))
        wrong = ", ".join(f"'{k}'" for k, m in others if not same(m))
        if wrong:
            warn(f"hazard_plot(): {wrong} was not fitted to the times and events of '{name}' (another data set, or rows removed for missing values); the "
                 f"non-parametric curve is that of '{name}'")


def _complete(n, *columns):
    """Refuses new data without rows or with missing values."""
    if not n:
        raise InvalidInputError("hazard_plot(): newdata has no rows")
    bad = np.zeros(n, dtype=bool)
    for v in columns:
        if v is not None and np.size(v):
            bad |= np.isnan(np.asarray(v, dtype=np.float64).reshape(n, -1)).any(axis=1)
    if bad.any():
        raise InvalidInputError(f"hazard_plot(): newdata has missing values in row(s) {', '.join(str(i + 1) for i in np.flatnonzero(bad))}")


def _fitted(m, newdata, type, causes, at, conf_int, level):
    """The names of the rows, and for every cause the estimates and limits, one row per row of the design."""
    out = {}
    if isinstance(m, ParSurvFit):
        if newdata is None:
            D, names = m._profile()
        else:
            D = m._design(newdata)
            names = newdata_labels(m, newdata, len(D.X))
            _complete(len(D.X), D.X, D.offset, D.V)
        for k in causes:
            out[k] = m._predict(D, at, type, conf_int, level)
    else:
        rows, names = m._typical() if newdata is None else (m._rows_of(newdata), None)
        if newdata is not None:
            names = newdata_labels(m, newdata, len(rows.X))
            _complete(len(rows.X), rows.X, rows.offset, *(rows.by_cause or ()))
        S = stratum_columns(rows.strata, m.strata_levels) if n_strata_columns(m) else None
        for k in causes:
            if type == "survival":
                out[k] = m._incidence(rows, at, 0, conf_int, level)
            else:
                own = m.models[f"cause{k}"]
                out[k] = own._predict(Design(own._baseline, rows.X, rows.total(k), S, None, None), at, type, conf_int, level)
    none = np.full((len(names), len(at)), np.nan)
    return names, {k: (v[0], v[2], v[3]) if conf_int else (v, none, none) for k, v in out.items()}


def _reference(m, type, cause, level):
    """The non-parametric estimate of all subjects of a model: times, values, whether it is a step function; None where there is none."""
    if getattr(m, "interval", None) is not None:
        if type == "hazard":
            return None
        t, s, _, _ = m._reference()
        ok = np.isfinite(s) if type == "survival" else np.isfinite(s) & (s > 0)
        return t[ok], s[ok] if type == "survival" else np.asarray(_ew.ew(_ew.NEGLOG_FLOOR, s[ok])), False
    status, k = ((m.status > 0).astype(np.int32), 1) if type == "survival" else (m.status, cause)
    et, d, Y = event_counts(m.time, status, k, m.entry)
    if not len(et):
        return None
    if type == "survival":
        s = np.empty(len(et))
        check(lib.sc_np_curve_inc(len(et), d, Y, 2, s), "survival curve")
        return np.r_[0.0, et], np.r_[1.0, s], True
    if type == "cumhaz":
        return np.r_[0.0, et], np.r_[0.0, nelson_aalen(et, d, Y, upper_quantile(level))["cumhaz"]], True
    if len(et) < 2 or not kernel_end(et, Y) > 0:
        return None
    columns, _ = smoothed_hazard(et, d, Y, None, True, 201, upper_quantile(level))
    return columns["time"], columns["hazard"], False


@figure(omit=("interval", "shade"), type=tuple(QUANTITY))
def hazard_plot(x, d, newdata=None, type="hazard", cause=None, conf_int=True, level=0.95, times=None, grid=False, labels=None, cause_names=None):
    """Fitted hazard, cumulative hazard or survival of parametric models, with the non-parametric estimate of the same data.

    Use it to check the distribution of a model of :func:`parsurv`, or of :func:`csc` with a parametric baseline, against the data, or to compare
    several distributions. The dashed grey curve is the kernel-smoothed hazard, the Nelson-Aalen or the Kaplan-Meier estimate of all subjects; it should run
    close to the fitted curve where many subjects are at risk.

    Parameters
    ----------
    x : ParSurvFit, ParCSCFit, or a dict or list of them
        One model, or several with the same event types fitted to the same data; the keys of a dict are the names of the curves. A model without a name is
        called by its distribution.
    newdata : data frame or dict of columns, or None
        Covariate values, one curve per row, with the variables of strata(), offset(), anc and cause_offset. None: means of numeric covariates and
        most frequent levels, offset and shape covariates at their mean. Rows with missing values are refused.
    type : {"hazard", "cumhaz", "survival"}
        With several causes "survival" is the probability of no event of any cause.
    cause : int, list of int or None
        The causes that are drawn, one panel for each; None: all. Not used with type "survival".
    conf_int : bool
        Pointwise confidence intervals of the fitted curves (delta method) as shaded bands.
    level : float
        Level of the intervals.
    times : array-like or None
        Times at which the curves are computed, at least two; None: 201 times from 0 to the last observed time of the first model.
    grid : bool
        Light horizontal lines.
    labels : dict, list of str or None
        Names of the fitted curves in the legend.
    cause_names : list of str, dict or None
        Names of the causes: one for every cause of the data, or a dict from the number of a cause to its name.
    reference : bool
        The non-parametric estimate of all subjects of the first model, computed without case weights. It takes no account of covariates, so it is an
        approximate check of the curve at typical values. Interval-censored data have the Turnbull estimate, and none for type "hazard".
    title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
        As for the figure of :func:`km`.

    Returns
    -------
    FigureResult
        With ``fig``, ``ax`` (an array for several panels), ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` (model, profile, curve, cause, time,
        value, lower, upper; the rows of the reference have the curve "non-parametric (all subjects)") and ``save(file)``.

    Notes
    -----
    The axis of the hazard and of the cumulative hazard ends near the 99.5% quantile of the values and limits, so that the extreme tail does not flatten the
    curves; ``ylim`` changes it. Sources: ``sx_references("hazard_plot")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"time": 4 * r.weibull(1.5, 300), "status": np.ones(300, int), "x": r.normal(size=300)}
    >>> fits = {k: survx.parsurv("Event(time, status) ~ x", data, baseline=k) for k in ("weibull", "exponential")}
    >>> figure = survx.hazard_plot(fits, type="cumhaz")                                  # doctest: +SKIP
    >>> figure.save("hazard.pdf")                                                       # doctest: +SKIP
    """
    models, reference = _models(x), d.on("reference")
    first = next(iter(models.values()))
    by_cause = isinstance(first, ParCSCFit)
    if not by_cause:
        single_cause(cause)
    elif type == "survival" and cause is not None:
        raise InvalidInputError('type="survival" is the survival from all causes; cause does not apply')
    _check_models(models, type, reference)
    K = first.K if by_cause else 1
    causes = [0] if type == "survival" else chosen_causes(cause, K) if by_cause else [1]
    texts = cause_texts(cause_names, K)
    at = _core.seq(0, _core.reduce(_core.MAX, first.time), 201) if times is None else np.unique(np.asarray(times, dtype=np.float64))
    if type == "hazard":
        at = at[at > 0]
    if len(at) < 2:
        raise InvalidInputError("hazard_plot(): times must have at least two different values" + (" larger than 0" if type == "hazard" else ""))
    end = float(at[-1])
    fitted = {name: _fitted(m, newdata, type, causes, at, conf_int, level) for name, m in models.items()}
    keys = [(name, p) for name, (profiles, _) in fitted.items() for p in profiles]
    of_fit = [m for m, _ in keys] if len({p for _, p in keys}) == 1 else [p for _, p in keys] if len({m for m, _ in keys}) == 1 else [f"{m} | {p}" for m, p in keys]
    names = group_names(labels, of_fit)

    d.o["interval"] = conf_int
    quantity, ylab = QUANTITY[type]
    d.texts(xlab="Time", ylab=ylab, subtitle=f"{quantity} of the fitted parametric model" + (f", {percent_text(level)} pointwise intervals" if conf_int else ""))
    d.series(names)
    axes, rows = d.panels([texts[k] for k in causes] if K > 1 and type != "survival" else (None,), xmax=end), []

    def keep(model, profile, curve, k, t, y, lower, upper):
        n = len(t)
        rows.append({**{c: np.full(n, v, dtype=object) for c, v in (("model", model), ("profile", profile), ("curve", curve))}, "cause": np.full(n, k), "time": t,
                     "value": y, "lower": lower, "upper": upper})
    for ax, k in zip(axes, causes):
        ax.set_xlim(0 if times is None else float(at[0]), 1.02 * end)
        if grid:
            ax.grid(axis="y", color="#E6E6E6", linewidth=0.6)
            ax.set_axisbelow(True)
        i, high = 0, []
        for name, (profiles, parts) in fitted.items():
            for j, p in enumerate(profiles):
                y, lower, upper = (v[j] for v in parts[k])
                d.band(ax, i, at, lower, upper)
                d.line(ax, i, at, y)
                keep(name, p, names[i], k, at, y, lower, upper)
                high += [y, upper]
                i += 1
        ref = _reference(first, type, k, level) if reference else None
        if ref is not None:
            t, y, step = ref
            inside = t <= end
            last = min(end, _core.reduce(_core.MAX, first.time))                    # a step function goes on to the last observed time
            t, y = t[inside], y[inside]
            if step and len(t) and t[-1] < last:
                t, y = np.r_[t, last], np.r_[y, y[-1]]
            curve = REFERENCE if getattr(first, "interval", None) is None else TURNBULL
            d.entries[curve], = ax.plot(t, y, color="#737373", linewidth=1.2, linestyle=(0, (4, 2)), drawstyle="steps-post" if step else "default", zorder=1.8)
            none = np.full(len(t), np.nan)
            keep(next(iter(models)), "", curve, k, t, y, none, none)
            high.append(y)
        high = np.concatenate(high)
        high = high[np.isfinite(high)]
        top = 1.0 if type == "survival" else _ew.ew(_ew.MUL, float(_core.quantile(high, [0.995])[0]), 1.05) if len(high) else 1.0
        ax.set_ylim(0, 1.02 if type == "survival" else top if top > 0 else 1)
    return Table({c: np.concatenate([r[c] for r in rows]) for c in rows[0]})
