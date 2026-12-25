"""cif_plot(): the curves of cif_data() as a figure (r/R/cif.R)."""
import warnings

import numpy as np

from . import _core
from ._errors import InvalidInputError
from ._plot._curves import band_text, cause_texts, draw_cif, grid_step, group_names, mark_values, marked_rows, numbers_at_risk, percent_text
from ._plot._figure import figure
from .cif import INTERVALS, TYPES, _aj_curves, _models, cif_data
from .csc import CSCFit
from .finegray import FineGrayFit
from .methods import upper_quantile
from .nonparametric import AJFit, _aj_curve
from .results import Table

LAYOUTS = ("panels", "overlay", "stacked")
REFERENCE = "Aalen-Johansen, all subjects"


def _is_interval_censored(m):
    return getattr(m, "interval", None) is not None


def _shown(t, models):
    """The rows that are drawn: no curve of an aj() estimate goes beyond the last observed time of its group."""
    keep = np.ones(len(t), dtype=bool)
    for name, m in models.items():
        if isinstance(m, AJFit):
            for g, profile in enumerate(m.curves):
                own = (t["model"] == name) & (t["profile"] == profile)
                keep[own] = t["time"][own] <= _core.reduce(_core.MAX, m.time[m.group.codes == g])
    return keep


def _reference(m, causes, conf_int, level):
    """The Aalen-Johansen estimate of all subjects of a model, as columns of cif_data()."""
    zq, end = upper_quantile(level), _core.reduce(_core.MAX, m.time)
    K = int(m.status.max())
    cv, at, parts = _aj_curve(getattr(m, "entry", None), m.time, m.status, K, "greenwood", zq), grid_step(m.time, m.status, end), []
    n = len(at)
    for k in causes:
        F, se = (_core.step_at(cv["time"], cv[f"{v}.{k}"], at, 0) for v in ("cif", "se"))
        lower, upper = _core.cif_interval(F, se, zq) if conf_int else (np.full(n, np.nan),) * 2
        parts.append({"model": np.full(n, "Aalen-Johansen", dtype=object), "cause": np.full(n, k), "profile": np.full(n, "all subjects", dtype=object), "time": at, "cif": F,
                      "se": se, "lower": lower, "upper": upper, "step": np.ones(n, dtype=bool), "method": np.full(n, "delta method", dtype=object)})
    return {c: np.concatenate([p[c] for p in parts]) for c in parts[0]}


def _risk_rows(first, names, alone, reference):
    """The rows of the numbers at risk: the groups of an aj() estimate, or all subjects of the first model."""
    if isinstance(first, AJFit) and len(first.curves) > 1:
        rows = [(name, lambda at, g=g: first._at_risk(g, at, True)) for name, g in zip(names if alone else first.curves, first.curves)]
        return rows + ([("all subjects", lambda at: first._at_risk(None, at, True))] if reference else [])
    return [("all subjects", numbers_at_risk(first.time, getattr(first, "entry", None)))]


@figure(omit=("shade",), type=TYPES, layout=LAYOUTS, interval=INTERVALS)
def cif_plot(x, d, newdata=None, cause=None, type="profile", layout="panels", times=None, conf_int=None, level=None, B=200, rng=None, interval="cloglog", risk_table=True,
             band=True, reference=False, mark_times=None, percent=False, grid=False, labels=None, cause_names=None):
    """Cumulative incidence curves of one or several fitted models, for every cause, as a figure.

    Use it to show the incidence of every cause over time at chosen or typical covariate values or averaged over the sample, and to compare several models,
    or a model and the non-parametric estimate, in one figure. :func:`cif_data` gives the same curves as a table; ``fit.plot()`` draws one fit.

    Parameters
    ----------
    x : fit, dict or list of fits
        A model fitted by :func:`directcif`, :func:`fg` or :func:`csc` (Cox or parametric baselines), an :func:`aj` estimate, or a dict from names to
        these for a comparison (models with the same event types; those of a list are named "model 1", "model 2", ...).
    newdata : data frame or dict of columns, or None
        Covariate values, one curve per row, with the variables of strata() and offset(); every value must be known. It takes the place of type. Refused
        when x has only :func:`aj` estimates, which have no covariates.
    cause : int, list of int or None
        The causes that are drawn; None: all.
    type : {"profile", "marginal", "unadjusted"}
        Typical covariate values, the average of the curves of all subjects, or the same models without covariates, as in :func:`cif_data`.
    layout : {"panels", "overlay", "stacked"}
        One panel per cause, all causes in one panel, or the incidences of the causes on top of each other with the event-free probability above them (one
        panel per curve, without intervals and bands).
    times : array-like or None
        Times at which the curves are computed; the figure ends at the last of them. None: the event times (step functions) or 201 equally spaced times
        (parametric curves). A curve of an :func:`aj` estimate ends at the last observed time of its group.
    conf_int : bool or None
        Pointwise confidence intervals as shaded bands. The intervals of Fine-Gray and cause-specific Cox models come from a bootstrap, which needs rng.
        None: intervals, unless such a model is among those of x and rng is not given; then no curve has them.
    level : float or None
        Confidence level. None: that of the :func:`aj` estimates in x when they have one in common, otherwise 0.95.
    B : int
        Bootstrap samples for Fine-Gray and cause-specific Cox models; fewer than 2: no intervals. No effect on the other models.
    rng : int or numpy.random.Generator
        The random numbers of the bootstrap. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    interval : {"cloglog", "percentile"}
        Limits from the bootstrap standard error on the complementary log-log scale, or the percentiles of the bootstrap curves. No effect on models with
        the delta method.
    risk_table : bool
        The numbers at risk of any event below the curves: of every group of an :func:`aj` estimate, or of all subjects of the first model; with delayed
        entry only subjects who have entered. Not drawn for interval-censored data, where they are not defined.
    band : bool
        The simultaneous band of an estimate of ``aj(band=...)`` as dotted lines. No effect on other models.
    reference : bool
        The Aalen-Johansen estimate of all subjects of the first model, which takes no account of covariates. An unadjusted curve that departs from it shows
        a poor fit. Not available for interval-censored data.
    mark_times : array-like or None
        Times at which the cumulative incidence is marked and written, computed at exactly these times. A time outside the drawn part of a curve is left
        out; not used with layout "stacked".
    percent, grid : bool
        Probabilities as percentages; light horizontal lines.
    labels : dict, list of str or None
        Names of the curves in the legend: one for every curve (model and covariate values), or a dict from the names of the package to others.
    cause_names : list of str, dict or None
        Names of the causes: one for every cause of the data, or a dict from the number of a cause to its name.
    title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
        As for the figure of :func:`km`.

    Returns
    -------
    FigureResult
        With ``fig``, ``ax`` (an array for several panels), ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` (the columns of :func:`cif_data` and
        ``curve``, the name in the legend) and ``save(file)``.

    Notes
    -----
    The intervals are pointwise: each covers the incidence at its own time with the stated probability; they are not a band for the whole curve. The
    incidences of separate Fine-Gray models of the causes can add up to more than 1; a warning tells it, and the stacked figure says from what time.
    Sources: ``sx_references("cif_plot")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(6)
    >>> d = {"time": g.exponential(2, 200), "status": g.integers(0, 3, 200), "x": g.normal(size=200)}
    >>> fit = survx.directcif("Event(time, status) ~ x", d)
    >>> figure = survx.cif_plot(fit, newdata={"x": [0.0, 1.0]}, cause_names=["Relapse", "Death"])        # doctest: +SKIP
    >>> both = {"direct": fit, "Fine-Gray": survx.fg("Event(time, status) ~ x", d)}
    >>> figure = survx.cif_plot(both, rng=1, reference=True)                                             # doctest: +SKIP
    >>> figure.save("incidence.pdf")                                                                    # doctest: +SKIP
    """
    models = _models(x)
    first = next(iter(models.values()))
    if _is_interval_censored(first):
        if reference:
            raise InvalidInputError("reference = True (Aalen-Johansen) is not available for interval-censored data")
        risk_table = False
    marks = mark_values(mark_times)
    bootstrap = int(B) > 1 and any(isinstance(m, (FineGrayFit, CSCFit)) for m in models.values())
    conf_int = layout != "stacked" and (bool(conf_int) if conf_int is not None else not bootstrap or rng is not None)
    at = None if times is None else np.unique(np.asarray(times, dtype=np.float64))
    if at is not None and not (at > 0).any():
        raise InvalidInputError("nothing to plot: times must hold a time later than 0")
    t = cif_data(x, newdata=newdata, cause=cause, type=type, times=at, conf_int=conf_int, level=level, B=B, rng=rng, interval=interval)
    level, keep = t.attrs["level"], _shown(t, models)
    table = {c: t[c][keep] for c in t.names}
    if not keep.any() or not np.isfinite(table["cif"]).any():
        raise InvalidInputError("nothing to plot: no curve has a value at these times")
    K = first.K if hasattr(first, "K") else int(first.status.max())
    texts = cause_texts(cause_names, K)
    causes = sorted(set(table["cause"].tolist()))

    # one name for every curve: the model and the covariate values, only what distinguishes the curves
    keys = list(dict.fromkeys(zip(table["model"], table["profile"])))
    several_models = len({m for m, _ in keys} | ({"Aalen-Johansen"} if reference else set())) > 1
    several_profiles = len({p for _, p in keys}) > 1
    of_fit = [f"{m}: {p}" if several_models and several_profiles else m if several_models else p for m, p in keys]
    if reference:
        own = _reference(first, causes, conf_int, level)
        n = len(own["time"])
        table = {c: np.concatenate([v, own.get(c, np.full(n, np.nan))]) for c, v in table.items()}
        keys.append(("", "reference"))
        of_fit.append(REFERENCE)
    names = group_names(labels, of_fit)
    curve = dict(zip(keys, names))
    drawn = [curve[k] for k in zip(table["model"], table["profile"])] if not reference else [
        *(curve[k] for k in zip(table["model"][:-n], table["profile"][:-n])), *[names[-1]] * n]
    table["curve"] = np.array(drawn, dtype=object)

    marked = None
    if marks is not None:                                    # computed at these times, not read from the points of the curves
        with warnings.catch_warnings():                      # the messages about these curves were given above
            warnings.simplefilter("ignore")
            m = cif_data(x, newdata=newdata, cause=causes, type=type, times=marks, conf_int=False)
        marked = {c: m[c] for c in ("cause", "time", "cif")} | {"curve": np.array([curve.get(k) for k in zip(m["model"], m["profile"])], dtype=object)}
        if reference:
            cv = _aj_curve(getattr(first, "entry", None), first.time, first.status, K, "greenwood", upper_quantile(level))
            own = marked_rows([names[-1]], causes, marks, lambda i, k: _core.step_at(cv["time"], cv[f"cif.{k}"], marks, 0))
            marked = {c: np.concatenate([marked[c], own[c]]) for c in marked}

    simultaneous = band and layout != "stacked" and "band_lower" in table and bool(np.isfinite(table["band_lower"]).any())
    limits = f", {percent_text(level)} pointwise intervals" if np.isfinite(table["lower"]).any() else ""
    dotted = {band_text(m.curves.attrs.get("band")) for m in models.values() if isinstance(m, AJFit)} - {""} if simultaneous else ()
    what = t.attrs["description"] or "Aalen-Johansen estimate of the cumulative incidence"
    d.texts(xlab="Time", ylab="Probability" if layout == "stacked" else "Cumulative incidence",
            subtitle=what + limits + ("; dotted: simultaneous bands" if len(dotted) > 1 else "".join(dotted)))
    risk = _risk_rows(first, names, len(models) == 1, reference) if risk_table else None
    end = _core.reduce(_core.MAX, table["time"])
    draw_cif(d, {c.replace("band_", "band."): v for c, v in table.items()}, names, causes, [texts[k] for k in causes], layout, conf_int, simultaneous, marks, percent, grid,
             risk, end, len(causes) == K, marked)
    return Table(table)
