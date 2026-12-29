"""roc_curve(): ROC curves of predictors, for survival, competing risks and binary outcomes (r/R/zzf-roc.R). The numbers are in _roc.py, the printed report in
_roc_report.py."""
import math

import numpy as np

from . import _core, _ew, _evaluate, _refit, _render, _roc, _roc_report
from ._args import Unset, UnsetInt, public
from ._errors import InvalidInputError, InvalidTypeError, warn
from ._evaluate import shown, text
from ._models import chosen_rows
from ._plot._figure import MARKERS, figure
from ._result import Result
from ._risk import refuse_entry
from ._rng import resolve_seed
from ._roc_report import DESIGNS, ESTIMATORS, incidentlike
from ._settings import Record
from ._sources import _is_table, all_causes, by_source, call_named, cases, column, is_supermodel, risk_of, rows_of, score_of, sources, subjects
from ._validate import _is_pandas_categorical, numeric_vector, scalar, whole
from .assess import _default_times, _within
from .finegray import FineGrayFit
from .metrics import _design, _level
from .results import NamedMatrix, Table
from .risk_input import SurvXRisk

INTERVAL, SAMPLES = Unset("if"), UnsetInt(1000)                # the defaults that depend on the other arguments
BLOCKS = {"auc": None, "curves": None, "compare": "there is one predictor: nothing is compared", "cutoffs": "no cut-off was computed (cutoff = None)",
          "band": 'no band was computed: call roc_curve(band = "pointwise")', "validation": 'no validation was computed: call roc_curve(validation = "cv" or "bootstrap")',
          "auct": 'AUC(t) over the event times is computed with definition = "incident" or "static" only',
          "concordance": 'the concordance index is computed with definition = "incident" and one event type only',
          "coefficients": 'a regression model of the ROC curve is fitted with definition = "static" only', "baseline": 'a regression model of the ROC curve is fitted with definition = "static" only',
          "smooth": 'the curve is not smoothed: call roc_curve(outcome = , smooth = "binormal" or "kernel")',
          "empirical": 'the curve is not smoothed: call roc_curve(outcome = , smooth = "binormal" or "kernel")'}


def panel(d, grid=False):
    ax = d.panels()[0]
    if grid:
        ax.grid(color="#E6E6E6", linewidth=0.6)
        ax.set_axisbelow(True)
    return ax


def square(ax):
    """The unit square of an ROC curve."""
    for axis in "xy":
        getattr(ax, f"set_{axis}lim")(-0.02, 1.02)
    ax.set_box_aspect(1)


class SurvXROC(Result):
    """The result of :func:`roc_curve`. Attributes: ``auc`` (one row for each predictor and time), ``curves`` (one row for each point), ``compare``, ``cutoffs``, ``band``,
    ``auct``, ``concordance``, ``coefficients``, ``baseline``, ``smooth``, ``empirical``, ``partial`` and ``validation`` (None where not computed), ``kind``
    ("survival", "incident", "static" or "binary"), ``estimator``, ``controls``, ``span``, ``labels``, ``times``, ``cause``, ``n``, ``events``, ``level``, ``interval``,
    ``B``, ``censoring``, ``notes``, ``data`` (binary outcome), ``settings`` and ``model_call``."""
    _r_class = "SurvXROC"
    _slots = ("settings", "model_call", "kind", "curves", "auc", "compare", "cutoffs", "labels", "times", "cause", "n", "events", "estimator", "controls", "span", "level", "censoring",
              "notes", "auct", "concordance", "coefficients", "baseline", "interval", "B", "band", "validation", "partial", "smooth", "empirical", "data")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for an ROC analysis: it describes how predictors separate cases from controls and specifies no model of the outcome; simulate from the "
                    "fitted model instead")
        return f"{generic}() is not defined for the result of roc_curve(); use summary(), to_frame(), confint() and plot()"

    def _method_keys(self):
        return _roc_report.method_keys(self)

    def __repr__(self):
        return "\n".join(_roc_report.lines(self))

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    def to_frame(self, what="auc"):
        """One table of the analysis as a pandas data frame.

        Parameters
        ----------
        what : {"auc", "curves", "compare", "cutoffs", "band", "validation", "auct", "concordance", "coefficients", "baseline", "smooth", "empirical"}
            The areas, the points of the curves, the paired differences, the cut-offs, the pointwise band, the validated areas, AUC(t) at every event time, the
            concordance index, the coefficients and the baseline function of the static definition, the parameters or bandwidths of a smoothed curve, and the
            empirical curve behind it.
        """
        if not isinstance(what, str) or what not in BLOCKS:
            raise (InvalidInputError if isinstance(what, str) else InvalidTypeError)("what must be one of " + ", ".join(f'"{k}"' for k in BLOCKS))
        out = getattr(self, what)
        if out is None:
            raise InvalidInputError(BLOCKS[what])
        return (out["table"] if what == "smooth" else out).to_frame()

    def confint(self, parm=None, level=None):
        """The confidence limits of the areas.

        Parameters
        ----------
        parm : str, int or list, optional
            Names or numbers (from 0) of the rows; None: all.
        level : float, optional
            The level of the analysis; another one needs a new call of :func:`roc_curve`.
        """
        if level is not None and _level(level) != self.level:
            raise InvalidInputError(f"the intervals were computed at level {text(self.level)}; call roc_curve(level = {level})")
        a = self.auc
        names = list(a["source"]) if self.kind == "binary" else [f"{s} (time {t})" for s, t in zip(a["source"], _render.trimmed(a["time"]))]
        rows = list(range(len(names))) if parm is None else chosen_rows(parm, names, "row")
        return NamedMatrix(np.column_stack([a["lower"], a["upper"]])[rows], [names[i] for i in rows], ["lower", "upper"])

    @figure(omit=("shade",), what=("curve", "auc"))
    def plot(self, d, what="curve", time=None, band=True, empirical=True, partial=True, grid=False):
        """The ROC curves, or the area under them over time.

        Parameters
        ----------
        what : {"curve", "auc"}
            "curve": the predictors at one time, or one predictor at all its times. "auc": the area against time (not for a binary outcome).
        time : float, optional
            One of the evaluated times. None: with several predictors the last one.
        band : bool
            The pointwise band of the curve, or the simultaneous band of AUC(t), where computed.
        empirical : bool
            The empirical curve behind a smoothed one.
        partial : bool
            The grey strip that shows the range of the partial area.
        interval : bool
            The vertical confidence intervals of AUC(t), or the confidence rectangles of a kernel curve at the thresholds.
        reference : bool
            The line of no separation.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`. The caption says how to read the figure and names what is drawn.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        if time is not None:
            if self.kind == "binary":
                raise InvalidInputError("a binary outcome has no time")
            if not np.isscalar(time) or isinstance(time, (bool, str)) or time not in self.times.tolist():
                raise InvalidInputError(f"time must be one of: {shown(self.times)}")
        how = ESTIMATORS[self.estimator]
        about = how + " estimate" * (self.smooth is None) if self.kind == "binary" else f"{DESIGNS[self.kind]}; {how}"
        d.texts(subtitle=about[0].upper() + about[1:])
        return (self._draw_area if what == "auc" else self._draw_curves)(d, time, band, grid, *((empirical, partial) if what == "curve" else ()))

    def _draw_curves(self, d, time, band, grid, empirical, partial):
        a, many = self.auc, len(self.times) > 1
        if time is None and many and len(self.labels) > 1:
            time = float(self.times[-1])
        by_time = many and time is None
        cells = [i for i, t in enumerate(a["time"]) if self.kind == "binary" or time is None or t == time]
        cells = [i for i in cells if len(_roc.of_curve(self, a["source"][i], a["time"][i]))]
        if not cells:
            raise InvalidInputError(f"there is no curve at time {text(time)}: it has no case or no control")
        when = _render.trimmed(self.times)
        names = [f"time {when[i]}" if by_time else a["source"][i] for i in cells]
        d.series([f"{k} (AUC {v})" for k, v in zip(names, _render.num(a["auc"][cells]))])
        ax, less, parts, told = panel(d, grid), lambda v: np.asarray(_ew.ew(_ew.COMPLEMENT, v)), [], []

        def rows(table, i, by_time=True):
            here = table["source"] == a["source"][i]
            return np.flatnonzero(here if self.kind == "binary" or not by_time else here & (table["time"] == a["time"][i]))
        if partial and self.partial is not None:
            p = self.partial
            if p["focus"] == "specificity":
                ax.axvspan(_ew.ew(_ew.COMPLEMENT, p["hi"]), _ew.ew(_ew.COMPLEMENT, p["lo"]), color="#7F7F7F", alpha=0.15, linewidth=0, zorder=0.2)
            else:
                ax.axhspan(p["lo"], p["hi"], color="#7F7F7F", alpha=0.15, linewidth=0, zorder=0.2)
            told.append(f"Grey strip: range of the partial area ({p['focus']} {text(p['lo'])} to {text(p['hi'])}).")
        d.reference_line(ax)
        rect = self.cutoffs if d.on("interval") and self.estimator == "kernel" and self.cutoffs is not None and "sensitivity_lower" in self.cutoffs else None
        boxes = False
        for i, cell in enumerate(cells):
            if band and self.band is not None:
                r = rows(self.band, cell)
                d._keep(d.bands, i, ax.fill_between(self.band["fpr"][r], self.band["lower"][r], self.band["upper"][r], color=d.col[i], alpha=d.o["alpha"], linewidth=0, zorder=1))
            if empirical and self.empirical is not None:
                r = rows(self.empirical, cell, False)
                x, y = less(self.empirical["specificity"][r]), self.empirical["sensitivity"][r]
                ax.plot(x, y, color=d.col[i], alpha=0.55, linewidth=0.7, zorder=1.8)
                parts.append((d.names[i], "empirical", x, y))
            r = rows(self.curves, cell)
            x, y = less(self.curves["specificity"][r]), self.curves["sensitivity"][r]
            d.line(ax, i, x, y, zorder=2.2)                    # straight between the points: the area is the AUC also with ties
            parts.append((d.names[i], "curve", x, y))
            if rect is not None:
                r = [j for j in rows(rect, cell) if np.isfinite([rect["sensitivity_lower"][j], rect["specificity_lower"][j]]).all() and (self.interval == "if" or rect["criterion"][j] == "threshold")]
                for j in r:
                    boxes, left, right = True, *(float(less(rect[k][j])) for k in ("specificity_upper", "specificity_lower"))
                    ax.fill([left, right, right, left], np.repeat([rect["sensitivity_lower"][j], rect["sensitivity_upper"][j]], 2), fill=False, edgecolor=d.col[i], linestyle=d.lty[i], linewidth=0.8, zorder=2.4)
                d.points(ax, i, less(rect["specificity"][r]), rect["sensitivity"][r], marker="o", size=4)
        square(ax)
        if empirical and self.empirical is not None:
            told.append("Thin lines: empirical curve.")
        if band and self.band is not None:
            told.append(f"Shaded: pointwise {_render.pct(self.level)} " + ("bootstrap band." if self.B else "band (Zou et al. 1997)."))
        if boxes:
            told.append(f"Boxes: confidence rectangles at the thresholds ({_render.pct(self.level)} per side).")
        d.texts(title="ROC curve" if self.kind == "binary" else f"ROC curves of {self.labels[0]}" if by_time else f"ROC curve at time {text(a['time'][cells[0]])}",
                xlab="1 - specificity", ylab="Sensitivity",
                caption=" ".join(["The closer a curve is to the top-left corner the better" + ("; the dashed diagonal is no separation." if d.on("reference") else "."), *told]))
        size = [len(p[2]) for p in parts]
        return Table({"curve": np.repeat(_roc.objects(p[0] for p in parts), size), "part": np.repeat(_roc.objects(p[1] for p in parts), size),
                      "fpr": np.concatenate([p[2] for p in parts]), "sensitivity": np.concatenate([p[3] for p in parts])})

    def _draw_area(self, d, time, band, grid):
        if self.kind == "binary":
            raise InvalidInputError('what = "auc" draws the AUC over time; a binary outcome has no time (to_frame() gives the values)')
        if time is not None:
            raise InvalidInputError('time chooses the time of what = "curve"; what = "auc" draws all times')
        smooth = incidentlike(self)
        t = self.auct if smooth else self.auc
        d.series(self.labels)
        ax, told, drawn = panel(d, grid), [], {"source": t["source"], "time": t["time"], "auc": t["auc"]}
        d.reference_line(ax, y=0.5)
        limits = np.isfinite(self.auc["lower"]).any()
        gap = 0.0
        for i, k in enumerate(self.labels):
            r = np.flatnonzero(t["source"] == k)
            x = t["time"][r]
            if smooth:
                d.line(ax, i, x, t["auc"][r])
                r = np.flatnonzero(self.auc["source"] == k)
                if limits and d.on("interval"):                # at the chosen times
                    gap = d._scale_gap(self.times)
                    d._keep(d.bands, i, ax.vlines(self.auc["time"][r] + (i - (len(self.labels) - 1) / 2) * gap, self.auc["lower"][r], self.auc["upper"][r], color=d.col[i], linewidth=d.lwd[i], zorder=2))
                continue
            d.intervals(ax, i, x, t["auc"][r], t["lower"][r], t["upper"][r])
            if band and "band_lower" in t:
                for y in ("band_lower", "band_upper"):
                    d._keep(d.bands, i, ax.plot(x, t[y][r], color=d.col[i], linestyle=(0, (1, 1.2)), linewidth=0.9, zorder=1.5)[0])
        if not smooth:
            drawn.update({k: t[k] for k in ("lower", "upper", "band_lower", "band_upper") if k in t})
        if len(self.times) == 1 and not smooth:                # one place on the axis, not a range of times
            at = float(self.times[0])
            ax.set_xlim(0.8 * at, 1.2 * at)
            ax.set_xticks([at], [text(at)])
        if limits and d.on("interval"):
            told.append(f"Vertical bars: {_render.pct(self.level)} confidence intervals.")
        if band and not smooth and "band_lower" in t:
            told.append(f"Thin dotted lines: simultaneous {_render.pct(self.level)} band.")
        d.texts(title="Time-dependent AUC", xlab="Time", ylab="AUC", caption=" ".join(["Higher is better" + ("; the dashed line at 0.5 is no separation." if d.on("reference") else "; 0.5 is no separation."), *told]))
        return Table(drawn)


# ---------------------------------------------------------------------------------------------- the arguments
class _Options:
    """What the estimators share: the cut-offs, the partial area, smoothing and resampling."""

    def __init__(self, **values):
        self.__dict__.update(values)


def _number(v, name, ok, what):
    v = scalar(v, name)
    if not (math.isfinite(v) and ok(v)):
        raise InvalidInputError(f"{name} must be {what}")
    return v


def _refuse(names, message):
    given = [k for k, v in names.items() if v]
    if given:
        raise InvalidInputError(message.format(", ".join(given)))


def _cutoff_options(cutoff, target, cost):
    known = _roc.CRITERIA + _roc.MODEL_CRITERIA
    cutoff = [] if cutoff is None else [cutoff] if isinstance(cutoff, str) else cutoff
    if not isinstance(cutoff, (list, tuple, np.ndarray)) or not all(isinstance(k, str) and k in known for k in cutoff):
        raise InvalidInputError("cutoff must be None or any of " + ", ".join(f'"{k}"' for k in known))
    if {"sens", "spec", "ppv", "npv"} & set(cutoff):
        if target is None or not _is_number(target) or not 0 <= target <= 1:
            raise InvalidInputError('cutoff = "sens", "spec", "ppv" or "npv" needs target, the value to reach (between 0 and 1)')
        target = float(target)
    elif target is not None:
        raise InvalidInputError('target is used only with cutoff = "sens", "spec", "ppv" or "npv"')
    cost = _number(cost, "cost", lambda v: v > 0, "a positive number: the cost of a false negative relative to that of a false positive")
    if cost != 1 and "cost" not in cutoff:
        raise InvalidInputError('cost is used only with cutoff = "cost"')
    return list(dict.fromkeys(str(k) for k in cutoff)), target, cost


def _is_number(v):
    return isinstance(v, (int, float, np.number)) and not isinstance(v, bool)


def _without_prevalence(cutoff):
    bad = [k for k in cutoff if k in ("accuracy", "cost", "kappa", "ppv", "npv", "ppv_npv", "proc01", "min_p")]
    if bad:
        raise InvalidInputError(f'cutoff = "{bad[0]}" needs the proportion of cases, which incident cases do not have; use a criterion of sensitivity and specificity alone')


def predictors(x, data):
    """The predictors by name: a numeric marker as an array, everything else as it is (.roc_sources)."""
    if isinstance(x, str):
        x = [x]
    elif isinstance(x, dict) and not hasattr(x, "_r_class"):
        pass
    elif isinstance(x, (list, tuple)) and len(x) and all(_is_number(v) for v in x):
        x = {"marker": np.asarray(x, dtype=np.float64)}
    elif hasattr(x, "columns") or _is_table(x) and np.ndim(x) > 1:
        raise InvalidTypeError("x is a table of numbers: give one marker as a vector, several as a dict, predicted risks as risk_input(matrix, times=...)")
    elif _is_table(x) and not hasattr(x, "_r_class"):
        x = {"marker": x}
    elif not isinstance(x, (list, tuple)):
        x = [x]
    if not len(x):
        raise InvalidInputError("x is empty")
    named = isinstance(x, dict)
    out, names = [], [str(k) for k in x] if named else [""] * len(x)
    for i, v in enumerate(x.values() if named else x):
        if isinstance(v, str):
            names[i] = names[i] or v
            v = column(v, data, "x")
        ours = hasattr(v, "_r_class")
        if not ours and _is_table(v) or isinstance(v, (list, tuple)):
            try:
                if np.ndim(v) != 1:
                    raise TypeError
                v = np.ascontiguousarray(numeric_vector(v, "x"))
            except (TypeError, ValueError):
                raise InvalidTypeError(f"element {i + 1} of x must be a numeric marker, a column name of data, a fitted model or a risk_input() object") from None
        elif not ours and (v is None or isinstance(v, (bool, dict, set, bytes))):
            raise InvalidTypeError(f"element {i + 1} of x must be a numeric marker, a column name of data, a fitted model or a risk_input() object")
        if not names[i]:
            many = f" {i + 1}" if len(x) > 1 else ""
            names[i] = (f"marker {i + 1}" if isinstance(v, np.ndarray) else (v.label if v.label != "risk" else f"risk {i + 1}") if isinstance(v, SurvXRisk) else
                        (getattr(v, "_r_class", None) or type(v).__name__) + many)
        out.append(v)
    if len(set(names)) < len(names):
        raise InvalidInputError("the sources need different names (give a dict)")
    return dict(zip(names, out))


def _complete(name, v, n):
    if len(v) != n:
        raise InvalidInputError(f"{name}: the marker has {len(v)} values but there are {n} subjects")
    if not np.isfinite(v).all():
        raise InvalidInputError(f"{name}: the marker has missing or infinite values; remove those subjects from the data")
    return v


def _models_of(named, landmark=None):
    models = {k: v for k, v in named.items() if not isinstance(v, np.ndarray)}
    return sources(models, landmark) if models else {}


def _left_note(left):
    return [f"{left} subject{'s' if left > 1 else ''} with a missing value in a variable of the models left out"] if left else []


def _event_counts(time, c, cause, times, w=None):
    """subjects with the cause by each time; a subject with weight 0 is not in the data set that the weights describe"""
    on = (c == cause) if w is None else (c == cause) & (np.asarray(w) > 0)
    return np.array([np.count_nonzero(on & (time <= t)) for t in times], dtype=float)


def _positive_times(times, default):
    ts = np.unique(np.asarray(default() if times is None else numeric_vector(np.atleast_1d(times) if np.isscalar(times) else times, "times"), dtype=np.float64))
    if not len(ts) or not np.isfinite(ts).all() or (ts <= 0).any():
        raise InvalidInputError("times must be positive numbers")
    return ts


def _quartiles(time):
    return _ew.ew(_ew.SIGNIF, _core.quantile(time, [0.25, 0.5, 0.75], 1), 2)


def _beyond(ts, time, notes):
    last = _core.reduce(_core.MAX, time)
    if (ts > last).any():
        told = f"UNRELIABLE VALUES at time {shown(ts[ts > last])}: it is beyond the last observed time ({text(last)}), where no subject is under observation"
        notes.append(told)
        warn(f"roc_curve(): {told}")


def _missing_curves(x, why):
    lost = np.isnan(x.auc["auc"])
    if lost.any():
        when = _evaluate.fmt.format_real(x.auc["time"])
        x.notes.append(f"{why}: {', '.join(dict.fromkeys(f'{s} at {t}' for s, t, k in zip(x.auc['source'], when, lost) if k))}")


# ---------------------------------------------------------------------------------------------- the function
@public(definition=("cumulative", "incident", "static"), controls=("all", "event_free"), se=("estimated", "conservative"), link=("probit", "logit"), basis=("log", "linear"),
        interval=("if", "bootstrap", "none"), band=("none", "pointwise", "simultaneous"), validation=("none", "cv", "bootstrap"), focus=("specificity", "sensitivity"),
        smooth=("none", "binormal", "kernel"), test=("none", "venkatraman"))
def roc_curve(x, time=None, status=None, data=None, outcome=None, times=None, cause=None, definition="cumulative", estimator=None, span=None, controls="all", censoring=None,
              check_censoring=True, se="estimated", level=0.95, weights=None, cluster=None, predict=None, cutoff="youden", target=None, entry=None, tau=None, link="probit", basis="log",
              degree=1, rho=1, trim=0.02, cost=1, interval=INTERVAL, band="none", B=SAMPLES, rng=None, landmark=None, fit=None, validation="none", folds=10, partial=None,
              focus="specificity", smooth="none", adjust=1, thresholds=None, test="none", eps=0.05):
    """ROC curves of risk predictions and markers, for survival, competing risks and binary outcomes.

    Time-dependent ROC curves, the area under them (AUC) with confidence intervals and paired comparisons, predictive values and cut-offs, for one or several
    predictors: fitted models, risks of :func:`risk_input` or numeric markers (larger values meaning higher risk). For a time t the cases are the subjects with the
    event of interest by t and the controls the other subjects at t (cumulative cases, dynamic controls; Heagerty, Lumley and Pepe 2000; Blanche, Dartigues and
    Jacqmin-Gadda 2013). With ``definition="incident"`` the cases have the event at t and the controls are event-free beyond t (Heagerty and Zheng 2005); AUC(t) over
    the event times and its weighted mean, a concordance index, are given too. With ``definition="static"`` the controls are those event-free at the fixed time `tau`
    (Cai et al. 2003). With `outcome` the classical ROC curve of a binary outcome is computed (DeLong, DeLong and Clarke-Pearson 1988).

    Use it when the question is how well a marker or a predicted risk separates subjects with and without the event by a time (or a binary outcome), at which
    threshold, and whether one predictor separates better than another; "incident" when the question is how that ability changes over the follow-up; "static" when it
    is how early before the event the marker separates future cases from subjects who stay event-free for long.

    Use something else when calibration, the Brier score, the concordance index or decision curves are wanted (:func:`assess`), or the net benefit of a threshold
    (:func:`decision_curve`).

    Parameters
    ----------
    x : fitted model, SurvXRisk, array-like, str, list of str, or dict
        A model, risks of :func:`risk_input`, a marker, names of columns of `data`, or a dict of these by name; several predictors are compared, paired on the same
        subjects.
    time, status : array-like or str, optional
        Follow-up time and event indicator (0 censored, 1, 2, ... the causes), as vectors or names of columns; taken from a fitted model when omitted.
    data : pandas or polars data frame, or dict of columns, optional
        The outcome, the markers and the covariates of the models.
    outcome : array-like or str, optional
        Binary outcome instead of `time` and `status`: 0/1, logical or a categorical with two levels (the second level is the case).
    times : float or array-like, optional
        Times t of the curves; default: the quartiles of the event times of interest, or the times of the risks of :func:`risk_input`.
    cause : int
        Event type of interest (default 1).
    definition : {"cumulative", "incident", "static"}
        Cases with the event by t; with the event at t against controls event-free beyond t; or with the event at t against controls event-free beyond `tau` (one event
        type only).
    estimator : str, optional
        "cumulative": "ipcw" (default; inverse probability of censoring weighting, Blanche et al. 2013), "km" (Kaplan-Meier and Bayes' theorem) or "nne" (nearest
        neighbour), both of Heagerty et al. (2000), "recursive" and "cox" (Chambless and Diao 2006) or "weighted" (Li, Greene and Hu 2018); all but "ipcw" are for one
        event type only. "incident": "cox" (default; constant coefficient), "schoenfeld" (smoothed scaled Schoenfeld residuals) or "local" (local linear partial
        likelihood); the last two let the effect of the marker change over time (Heagerty and Zheng 2005). "static": "regression".
    span : float, optional
        Between 0 and 1, without a default. "nne": half-width of the neighbourhood as a proportion of the subjects; "weighted": proportion of the subjects in a
        neighbourhood; "schoenfeld" and "local": proportion of the event times in the smoothing window.
    controls : {"all", "event_free"}
        With competing risks and "ipcw": every subject who is not a case, or only those without any event by t.
    censoring, check_censoring : optional
        Censoring model of the weights, as in :func:`assess` ("ipcw" only).
    se : {"estimated", "conservative"}
        Whether the standard errors include the estimation of the censoring distribution.
    level : float
        Confidence level.
    weights : array-like or str, optional
        Case weights.
    cluster : array-like or str, optional
        Cluster identifier for cluster-robust standard errors.
    predict : function or dict of functions, optional
        Prediction function for models of other packages, as in :func:`assess`.
    cutoff : str, list of str or None
        Criteria for a threshold: "youden" (largest sensitivity + specificity - 1), "accuracy", "sens" and "spec" (the other one is largest with sensitivity,
        specificity, at least `target`), "topleft" (Perkins and Schisterman 2006), "cost"; "sens_spec", "max_min", "product", "odds_ratio", "kappa", "minimax", "ppv",
        "npv", "ppv_npv", "proc01" (Lopez-Raton et al. 2014) and "min_p" (largest chi-square, with the corrected p-value of Altman et al. 1994; binary outcome). From
        a model of a binary outcome: "youden_normal", "youden_boxcox", "youden_kernel" (Fluss et al. 2005) and "youden_bagged" (Thiele and Hirschfeld 2021; with
        ``interval="bootstrap"``). None: no threshold.
    target : float, optional
        Target value of "sens", "spec", "ppv" and "npv".
    entry : array-like or str, optional
        "incident": entry times of subjects with delayed entry; taken from a fitted model with delayed entry when omitted.
    tau : float, optional
        "incident": upper limit of the concordance index (default: the last event time). "static" (required): the controls are the subjects event-free at `tau`;
        `times` may not exceed it.
    link : {"probit", "logit"}
        "static": link of the sensitivity.
    basis : {"log", "linear"}
    degree : {1, 2, 3}
        "static": the sensitivity depends on a polynomial of this degree in log(time) or time.
    rho : float
        "static": weight of the subjects censored before `tau`; 0 leaves them out.
    trim : float
        "static": the coefficients are estimated from the thresholds between the quantiles `trim` and ``1 - trim`` of the marker.
    cost : float
        ``cutoff="cost"``: cost of a false negative relative to a false positive.
    interval : {"if", "bootstrap", "none"}
        Intervals of the AUC and of the paired differences: influence functions (the default where they exist: binary outcomes and "ipcw"), percentile bootstrap (with
        intervals of the cut-offs) or none (the default elsewhere).
    band : {"none", "pointwise", "simultaneous"}
        "pointwise": bootstrap band of the curve at fixed false positive rates; "simultaneous": band of AUC(t) and of its differences over all `times` ("ipcw", at least
        two times).
    B : int
        Number of bootstrap samples, multiplier draws or permutations (at least 100; default 1000), and of the samples of ``validation="bootstrap"`` (default 200).
    rng : int or numpy.random.Generator
        Required when random numbers are used. A whole number gives the numbers of R with ``rng = "core"`` and that seed.
    landmark : float, optional
        One time s: the subjects still at risk at s are evaluated and `times` are counted from it, as in :func:`assess` ("cumulative" only). `time` and `status` are
        needed for markers, predicted risks and landmark supermodels. A model fitted with delayed entry is evaluated in this way only.
    fit : function or dict of functions, optional
        ``function(data)`` that returns the fitted model, for `validation`; default: a model of this package is refitted from its stored call.
    validation : {"none", "cv", "bootstrap"}
        Validation of the AUC by refitting: cross-validation with `folds` folds, or optimism correction.
    folds : int
        Number of folds.
    partial : two floats, optional
        Range of the specificity (or sensitivity, see `focus`) over which the partial area is computed, for example ``(0.9, 1)`` (McClish 1989).
    focus : {"specificity", "sensitivity"}
        The quantity to which `partial` refers.
    smooth : {"none", "binormal", "kernel"}
        Binary outcome: the empirical step curve, the binormal curve by maximum likelihood (Metz, Herman and Shen 1998) or the curve of kernel estimates of both
        distributions (Zou, Hall and Shapiro 1997). AUC, partial area, cut-offs and figure are then those of the smoothed curve.
    adjust : float
        "kernel": multiplier of both bandwidths.
    thresholds : array-like, optional
        "kernel": values of the predictor at which sensitivity and specificity are given with their confidence rectangle.
    test : {"none", "venkatraman"}
        Permutation test that two predictors of a binary outcome have the same curve (Venkatraman and Begg 1996), with `B` permutations.
    eps : float
        ``cutoff="min_p"``: the fraction of positives is kept between `eps` and ``1 - eps``.

    Returns
    -------
    SurvXROC
        ``curves`` (source, time, threshold, sensitivity, specificity, ppv, npv), ``auc``, ``compare`` (paired differences), ``cutoffs``, ``auct`` (AUC at every event
        time) and ``concordance`` (incident), ``coefficients`` and ``baseline`` (static), ``band``, ``validation``, ``smooth``, ``empirical`` and ``notes``; tables that
        were not asked for are None. ``to_frame(what)`` gives a table as a data frame, ``confint()`` the intervals, ``plot("curve")`` and ``plot("auc")`` the figures.

    Notes
    -----
    A subject is classified as positive when the predictor is at least the threshold; tied values count one half in the area. The predictive values are those of Uno et
    al. (2007) for the weighting estimator. Standard errors come from the influence functions of Blanche et al. (2013), for a binary outcome from DeLong et al. (1988).
    A cut-off chosen on the data that are used to report its sensitivity and specificity gives optimistic values.

    Incident definition: the sensitivity at t is the share of the risk set above the threshold, each subject weighted by exp(M gamma(t)). With competing risks gamma(t)
    is that of the cause-specific hazard and the controls are free of every cause (Saha and Heagerty 2010); there is no concordance index then. The marker has one value
    per subject: a vector, or the linear predictor of a model. No standard error and no predictive values are computed.

    Static definition: the sensitivity is a regression on the event time, the false positive rate is unspecified (Cai et al. 2003, models (3) and (4) without
    covariates). With ``rho > 0`` the censored subjects contribute by the Kaplan-Meier estimator, and the curve need not be exactly monotone.

    The partial area is standardised to ``[1 + (A - chance) / (width - chance)] / 2``: 0.5 is no better than chance within the range, 1 a perfect curve there. For
    time-dependent curves it is an extension. Partial areas over different ranges are not comparable.

    The bootstrap draws subjects or whole clusters; estimated censoring weights are estimated again in every sample. Risks of fitted models are resampled without
    refitting: these intervals describe the sampling of the evaluation data, `validation` the optimism of the fit.

    Smoothed curves. The binormal curve assumes that some increasing transformation of the predictor is normal among the cases and among the controls; only the order of
    the values is used, so a point has no threshold. The kernel curve depends on the bandwidth and on the scale of the predictor: in a simulation with log-normal values
    and a true AUC of 0.9 its AUC was 0.02 to 0.03 too low and the 95% interval covered the true value in 64 to 76% of the samples, against 94 to 95% after the logarithm.

    Interpreting the result. An AUC of 1 means that every case has a higher value than every control, 0.5 that the predictor does not separate them. The value at t refers
    to events by t (incident: to the subjects still at risk at t), not to the whole follow-up. A pointwise interval or band holds for one time or false positive rate, a
    simultaneous band for all the times together.

    Assumptions. Censoring independent of the event time and the predictors for the marginal weights (give `censoring` when it depends on covariates) and for "km"; "nne"
    allows censoring to depend on the predictor. "cox" of the incident definition assumes a constant hazard ratio of the marker (see :func:`ph_test`); the static
    definition the chosen dependence on the event time: compare another `degree` or `basis`.

    Messages. There is no curve at a time without a case or a control; times beyond the last observed time give a warning. Bootstrap samples without an estimate are left
    out and counted in a note. There is no binormal estimate when cases and controls are completely separated or give fewer than three runs.

    The function agrees with ``timeROC``, ``survivalROC``, ``pROC`` and ``risksetROC`` of R and with scikit-learn, scikit-survival and comprisk where these have the
    estimator. No package computes the static definition; it was compared with a binary regression (``rho=0``) and with the true values in a simulation.

    References
    ----------
    Heagerty PJ, Lumley T, Pepe MS (2000) Time-dependent ROC curves for censored survival data and a diagnostic marker. Biometrics 56:337-344.

    Blanche P, Dartigues JF, Jacqmin-Gadda H (2013) Estimating and comparing time-dependent areas under receiver operating characteristic curves for censored event times
    with competing risks. Statistics in Medicine 32:5381-5397.

    Heagerty PJ, Zheng Y (2005) Survival model predictive accuracy and ROC curves. Biometrics 61:92-105.

    DeLong ER, DeLong DM, Clarke-Pearson DL (1988) Comparing the areas under two or more correlated receiver operating characteristic curves. Biometrics 44:837-845.

    All references: ``sx_references("roc_curve")``.

    See Also
    --------
    roc_compare, roc_reg, roc_multiclass, assess, decision_curve, risk_input

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(1)
    >>> x, z = g.normal(size=200), g.normal(size=200)
    >>> t, c = g.exponential(np.exp(-x)), g.exponential(2, 200)
    >>> data = {"time": np.minimum(t, c), "status": (t <= c).astype(int), "x": x, "z": z}
    >>> r = survx.roc_curve(["x", "z"], time="time", status="status", data=data, times=[0.5, 1])
    >>> r.to_frame()[["source", "time"]].shape
    (4, 2)
    >>> ax = r.plot(time=1)
    >>> i = survx.roc_curve("x", time="time", status="status", data=data, definition="incident", estimator="schoenfeld", span=0.6)
    >>> bool(0.5 < i.concordance["concordance"][0] < 1)
    True
    """
    # what was asked for: every argument that has no meaning for the definition is named, never ignored
    incident, static, single = definition == "incident", definition == "static", outcome is not None
    _refuse({"link": link != "probit", "basis": basis != "log", "degree": degree is True or degree != 1, "rho": rho is True or rho != 1, "trim": trim != 0.02} if not static else {}, '{}: used only with definition = "static"')
    allowed = _roc.INCIDENT if incident else ("regression",) if static else _roc.CUMULATIVE
    chosen = allowed[0] if estimator is None else estimator
    if not isinstance(chosen, str) or chosen not in allowed:
        raise InvalidInputError(f'with definition = "{definition}" estimator must be one of ' + ", ".join(f'"{k}"' for k in allowed))
    lv = _level(level)
    cutoff, target, cost = _cutoff_options(cutoff, target, cost)
    if partial is not None:
        p = numeric_vector(partial, "partial") if np.ndim(partial) == 1 else np.empty(0)
        if len(p) != 2 or not np.isfinite(p).all() or (p < 0).any() or (p > 1).any() or p[0] == p[1]:
            raise InvalidInputError("partial must be two different numbers between 0 and 1, the limits of the range of the specificity (or sensitivity, see focus)")
        partial = {"lo": float(p.min()), "hi": float(p.max()), "focus": focus}
    elif focus != "specificity":
        raise InvalidInputError("focus is used only with partial =")
    if test != "none" and (not single or smooth != "none" or weights is not None or cluster is not None):
        raise InvalidInputError('test = "venkatraman" (Venkatraman & Begg 1996) compares the empirical curves of markers of a binary outcome: it is used with outcome =, without smooth =, '
                                "weights = and cluster =")
    eps = _number(eps, "eps", lambda v: 0 <= v < 0.5, "at least 0 and below 0.5")
    if eps != 0.05 and "min_p" not in cutoff:
        raise InvalidInputError('eps is used only with cutoff = "min_p"')
    of_model = [k for k in cutoff if k in _roc.MODEL_CRITERIA]
    if (of_model or "min_p" in cutoff) and (not single or smooth != "none"):
        raise InvalidInputError(f'cutoff = "{(of_model + ["min_p"])[0]}" is defined for the empirical curve of a binary outcome (outcome =, smooth = "none")')
    if weights is not None and set(of_model) - {"youden_bagged"}:
        raise InvalidInputError(f'cutoff = "{of_model[0]}" has no weighted form')
    adjust = _number(adjust, "adjust", lambda v: v > 0, "a positive number, the multiplier of the bandwidths")
    if adjust != 1 and smooth != "kernel":
        raise InvalidInputError('adjust is used only with smooth = "kernel"')
    if smooth != "none":
        if not single:
            raise InvalidInputError(f'smooth = "{smooth}" smooths the curve of a binary outcome (outcome =); the time-dependent curves are not smoothed'
                                    + (' (definition = "static" with link = "probit" is already a binormal model)' if static else ""))
        if weights is not None:
            raise InvalidInputError("weights = cannot be used with smooth =: the sources of the smoothed curves define neither a weighted likelihood nor a weighted bandwidth")
    if thresholds is not None:
        if smooth != "kernel":
            raise InvalidInputError('thresholds = gives the confidence rectangles of the kernel curve (Zou et al. 1997): it is used only with smooth = "kernel"')
        thresholds = numeric_vector(thresholds, "thresholds")
        if not len(thresholds) or not np.isfinite(thresholds).all():
            raise InvalidInputError("thresholds must be finite numbers, values of the predictor")
        thresholds = np.array(list(dict.fromkeys(thresholds.tolist())))
    s = None if landmark is None else scalar(landmark, "landmark")
    if s is not None:
        if not (math.isfinite(s) and s >= 0):
            raise InvalidInputError("landmark must be one finite, non-negative time")
        if definition != "cumulative" or single:
            raise InvalidInputError('landmark = is the evaluation of the subjects still at risk at that time: it is used with definition = "cumulative" and time and status')
    validated, folds = validation != "none", int(folds)
    if not validated and (fit is not None or folds != 10):
        raise InvalidInputError('fit = and folds are used only with validation = "cv" or "bootstrap"')
    if validated and (definition != "cumulative" or single or s is not None or chosen != "ipcw" or controls != "all" or censoring is not None):
        raise InvalidInputError('validation by refitting is that of assess(): definition = "cumulative" with time and status and the default estimator, controls and censoring, without '
                                "landmark =")

    # intervals, bands and random numbers
    asked = None if interval is INTERVAL else interval        # None: the influence functions where they exist, none otherwise
    own_band = smooth == "kernel" and band == "pointwise" and cluster is None and asked in (None, "if")            # analytic
    resampled = asked == "bootstrap" or band != "none" and not own_band
    if not (resampled or validated or test != "none") and (B is not SAMPLES or rng is not None):
        raise InvalidInputError('B and rng are used only with interval = "bootstrap", band =, validation = or test =')
    analytic = definition == "cumulative" and (single or chosen == "ipcw")
    if smooth != "none" and cluster is not None:
        if asked == "if":
            raise InvalidInputError('there is no cluster-robust standard error for a smoothed curve; use interval = "bootstrap" (whole clusters are resampled)')
        analytic = False
    if asked == "if" and not analytic:
        raise InvalidInputError("there is no influence-function standard error for " + (f'estimator = "{chosen}"' if definition == "cumulative" else f'definition = "{definition}"')
                                + '; use interval = "bootstrap"')
    asked = asked or ("if" if analytic else "none")
    if band == "simultaneous" and (not analytic or single):
        raise InvalidInputError('band = "simultaneous" is the band of AUC(t) over several times from the influence functions: definition = "cumulative" with estimator = "ipcw" and time and '
                                "status")
    if (resampled or test != "none") and B < 100:
        raise InvalidInputError("B must be a whole number >= 100")
    if "youden_bagged" in cutoff and asked != "bootstrap":
        raise InvalidInputError('cutoff = "youden_bagged" is the mean of the Youden thresholds of bootstrap samples (Thiele & Hirschfeld 2021): use it with interval = "bootstrap"')
    seed = resolve_seed(rng) if resampled or validated or test != "none" else None
    opt = _Options(interval=asked, band="analytic" if own_band else band, resampled=resampled, B=int(B), seed=seed, cutoff=cutoff, target=target, cost=cost, eps=eps, partial=partial,
                   smooth=smooth, adjust=adjust, thresholds=thresholds, test=test)
    if not incident and entry is not None:
        raise InvalidInputError('entry is used only with definition = "incident"')
    if not incident and not static and tau is not None:
        raise InvalidInputError('tau is used only with definition = "incident" or "static"')
    named = predictors(x, data)
    analytic_only = {"controls": controls != "all", "se": se != "estimated"}
    if single:
        _refuse({"time": time is not None, "status": status is not None, "times": times is not None, "cause": cause is not None, "censoring": censoring is not None,
                 "span": span is not None, "estimator": estimator is not None, **analytic_only, "predict": predict is not None, "definition": definition != "cumulative"},
                "with a binary outcome (outcome =) the arguments {} have no meaning: there is no follow-up time and no censoring")
        if not all(isinstance(v, np.ndarray) for v in named.values()):
            raise InvalidTypeError("with a binary outcome give numeric markers (for a model of a binary outcome, its fitted probabilities); the models of this package predict the risk by a "
                                   "time: use time and status")
        out = _binary(named, outcome, data, weights, cluster, lv, opt)
    elif definition != "cumulative":
        _refuse({"censoring": censoring is not None, "check_censoring": not check_censoring, **analytic_only, "cluster": cluster is not None, "predict": predict is not None,
                 "span": static and span is not None},
                'definition = "incident" uses the risk sets of the subjects, without censoring weights or analytic standard errors: {} = cannot be given' if incident else
                'definition = "static" is a binary regression without censoring weights, smoothing or analytic standard errors: {} = cannot be given')
        _without_prevalence(cutoff)
        limit = None
        if tau is not None:
            limit = _number(tau, "tau", lambda v: v > 0, "a positive number")
        if incident:
            if chosen == "cox" and span is not None:
                raise InvalidInputError('span is used only with estimator = "schoenfeld" or "local"')
            if chosen != "cox" and not (_is_number(span) and 0 < span <= 1):
                raise InvalidInputError(f'estimator = "{chosen}" needs span, the proportion of the event times in the smoothing window (between 0 and 1)')
            out = _incident(named, time, status, data, times, cause, chosen, None if span is None else float(span), lv, weights, opt, entry, limit)
        else:
            degree = whole(degree, "degree")
            if degree not in (1, 2, 3):
                raise InvalidInputError("degree must be 1, 2 or 3")
            how = {"tau": limit, "link": link, "basis": basis, "degree": degree, "rho": _number(rho, "rho", lambda v: v >= 0, "a non-negative number"),
                   "trim": _number(trim, "trim", lambda v: 0 <= v < 0.5, "at least 0 and below 0.5")}
            if limit is None:
                raise InvalidInputError('definition = "static" needs tau, the time that separates the cases (event up to tau) from the controls (event free at tau)')
            out = _static(named, time, status, data, times, cause, lv, weights, opt, how)
    else:
        if chosen in ("nne", "weighted"):
            if not (_is_number(span) and 0 < span < 1):
                raise InvalidInputError('estimator = "weighted" needs span, the proportion of the subjects in the neighbourhood of a marker value (between 0 and 1; Li et al. 2018)'
                                        if chosen == "weighted" else 'estimator = "nne" needs span, the half-width of the neighbourhood as a proportion of the subjects (between 0 and 1; '
                                        "Heagerty et al. 2000 use values of order n^(-1/3))")
            span = float(span)
        elif span is not None:
            raise InvalidInputError('span is used only with estimator = "nne" or "weighted"')
        if chosen != "ipcw":
            _refuse({"censoring": censoring is not None, **analytic_only}, f'estimator = "{chosen}" uses no censoring weights: {{}} = cannot be given')
        out = _cumulative(named, time, status, data, times, cause, chosen, span, controls, censoring, check_censoring, se, lv, weights, cluster, predict, opt, s, fit, validation, folds,
                          200 if B is SAMPLES else int(B))
    _roc.tables(out)
    if out.validation is not None:
        out.validation = Table(out.validation)
    out.notes = list(dict.fromkeys(out.notes))
    record = Record("roc_curve", {"times": out.times, "cause": out.cause, "definition": definition, "estimator": chosen, "span": span, "controls": controls, "censoring": censoring,
                                  "check_censoring": check_censoring, "se": se, "level": lv, "weights": weights, "cluster": cluster, "cutoff": cutoff, "target": target, "entry": entry,
                                  "tau": tau, "link": link, "basis": basis, "degree": degree, "rho": rho, "trim": trim, "cost": cost, "interval": asked, "band": band, "B": out.B, "rng": None,
                                  "landmark": s, "validation": validation, "folds": folds, "partial": partial, "smooth": smooth, "adjust": adjust, "thresholds": thresholds, "test": test,
                                  "eps": eps}, removed=out.__dict__.pop("removed", None), seed=seed,
                    seed_from=None if seed is None else "generator" if isinstance(rng, np.random.Generator) else "user")
    shown_call = {**({"times": [float(v) for v in out.times]} if len(out.times) else {"outcome": "..."}), "definition": definition}
    return SurvXROC(settings=record, _record=record, model_call=f"roc_curve({', '.join(named)}, {', '.join(f'{k}={v!r}' for k, v in shown_call.items())})", **vars(out))


# ---------------------------------------------------------------------------------------------- cumulative cases and dynamic controls
def _design_notes(weights, cluster, estimator, interval):
    out = [] if weights is None else ["case weights: the estimates are those of the data set in which subject i is repeated weight i times (an extension of the cited estimators)"]
    if cluster is not None:
        G = int(cluster.max()) + 1
        out.append(f"clusters: {G} clusters, resampled whole" if interval == "bootstrap" else "clusters have no effect without a standard error" if estimator != "ipcw" or interval == "none" else
                   f"clusters: {G} clusters; standard errors use influence functions summed within clusters (an extension)")
    return out


def _some(v, i):
    return None if v is None else v[i]


def _cumulative(named, time, status, data, times, cause, estimator, span, controls, censoring, check_censoring, se, level, weights, cluster, predict, opt, s, fit, validation, folds,
                replicates):
    labels, models = list(named), _models_of(named, s)
    stated = sorted({m.cause for m in models.values() if isinstance(m, SurvXRisk)})
    if len(stated) > 1:
        raise InvalidInputError(f"the risk_input objects refer to different causes ({', '.join(map(str, stated))})")
    cause = whole(cause, "cause", 1) if cause is not None else stated[0] if stated else 1
    if stated and stated[0] != cause:
        raise InvalidInputError(f"cause = {cause} but the risk_input objects are for cause {stated[0]}")
    if s is not None and ((time is None) != (status is None) or time is None and any(is_supermodel(m) or isinstance(m, SurvXRisk) for m in models.values())):
        raise InvalidInputError("with landmark = give time and status (the outcome of the whole follow-up, counted from the origin of the data)")
    tm, c, d, left, late = subjects(models, time, status, data)
    if s is None:
        refuse_entry("roc_curve", late)
    K, n_all, own, others = int(c.max()), len(tm), by_source(predict, labels, "predict", callable), {}
    if s is not None and K > 1:                               # as assess(): an fg() model is of one cause
        for k, m in models.items():
            if isinstance(m, FineGrayFit) and not is_supermodel(m) and own[k] is None:
                others[k] = all_causes(m, K, (m._data, data), k)
    w, cl = _design(weights, cluster, n_all, "roc_curve", d)
    keep = None
    if s is not None:
        keep, tm, c, d, w, cl = _within(s, tm, c, d, late, w, cl, "roc_curve")
    n, notes = len(tm), _left_note(left)
    if not (c == cause).any():
        raise InvalidInputError(f"no subject has the cause {cause} in the data")
    competing = bool(((c > 0) & (c != cause)).any())
    if competing and estimator != "ipcw":
        raise InvalidInputError(f'estimator = "{estimator}" is for one event type, but the data have competing events; use estimator = "ipcw"')
    ts = _positive_times(times, lambda: _default_times(list(models.values()) if len(models) == len(named) else [m for m in models.values() if not isinstance(m, SurvXRisk)], tm, c, cause))
    nt = len(ts)
    if s is not None:
        notes.append(f"landmark {text(s)}: {n} of {n_all} subjects are event-free and under observation at that time; times are counted from the landmark and the predictors are those of the "
                     "window after it")
    if others:
        notes.append(f"{', '.join(others)}: the risk after the landmark needs every cause; the other causes were fitted by fg() with the same formula on the data of the model and the "
                     "incidences made coherent (cif_coherent(); an extension)")
    _beyond(ts, tm, notes)
    values = {}
    for k, v in named.items():
        if isinstance(v, np.ndarray):
            v = v[keep] if keep is not None and len(v) == n_all else v                       # given for every subject: those at risk at the landmark
            values[k] = np.repeat(_complete(k, v, n).reshape(-1, 1), nt, axis=1)
        else:
            values[k] = np.ascontiguousarray(risk_of(models[k], d, ts, cause, n, k, own[k], s, keep, n_all, K, others.get(k)))
    each, W, cens, info, supplied = list(values.values()), None, None, None, False
    if estimator == "ipcw":
        made = _evaluate.censoring_weights(censoring, tm, c, d, ts, check_censoring, w, call_named)
        W, info, supplied = made["W"], made["info"], made["cens"] is None
        notes += made["notes"]
        cens = made["cens"] if se == "estimated" else None
        if se == "estimated" and supplied:
            notes.append("standard errors: the censoring weights were supplied by the user, so their estimation cannot be included; they are taken as known (conservative)")
    else:
        if opt.interval != "bootstrap":
            notes.append(f'no standard error or confidence interval is computed for estimator = "{estimator}"; interval = "bootstrap" gives them')
        if estimator == "km":
            notes.append("the Kaplan-Meier estimator need not give a monotone curve (Heagerty et al. 2000, sec. 2.2)")
        if estimator == "recursive":
            notes.append("the recursive estimator need not give a monotone curve (Chambless & Diao 2006)")
    notes += _design_notes(w, cl, estimator, opt.interval)
    if opt.band == "simultaneous" and nt < 2:
        raise InvalidInputError('band = "simultaneous" covers AUC(t) at all the times together: give at least two times')
    free = controls == "event_free"
    r = _roc.cumulative(tm, c, cause, each, ts, estimator, span, free, W, w, cl, cens, opt.band == "simultaneous")
    auc, compare = _roc.area_tables(r.auc, r.cov, labels, ts, level)
    events = _event_counts(tm, c, cause, ts, w)
    x = _roc.analysis(kind="survival", curves=_roc.curve_table(r, labels, ts), auc=auc, compare=compare, labels=labels, times=ts, cause=cause, n=n, events=events, estimator=estimator,
                      controls=controls, span=span, level=level, censoring=info, notes=notes, interval=opt.interval, removed=left)
    _missing_curves(x, "no curve where there is no case or no control at a time")
    if (events < 5).any():
        notes.append(f"fewer than 5 subjects have the cause by time {shown(ts[events < 5])}: the estimates at those times are unstable")
    if competing:
        notes.append(f"competing events present: controls are {'the subjects without any event by the time' if free else 'all subjects who are not cases (competing events included)'} "
                     "(Blanche et al. 2013)")
    x.cutoffs = _roc.cutoffs(x, opt)
    if opt.partial is not None:
        _roc.add_partial(x, opt)
    if validation != "none":
        x.validation = _validated(x, named, models, values, own, fit, d, tm, c, cause, validation, folds, replicates, w, cl, opt)
    if models and opt.resampled:
        notes.append("bootstrap: the subjects are resampled with their predicted risks, the models are not refitted, so the intervals do not include the uncertainty of the fit")

    def refit(i):
        """The estimate in a sample: supplied censoring weights are resampled, estimated ones are estimated again."""
        Wb = None if W is None else W[i] if supplied else _evaluate.censoring_weights(censoring, tm[i], c[i], rows_of(d, i), ts, False, _some(w, i), call_named)["W"]
        return _roc.cumulative(tm[i], c[i], cause, [v[i] for v in each], ts, estimator, span, free, Wb, _some(w, i))
    if opt.band == "simultaneous":
        _roc.simultaneous(x, r.aif, n, cl, opt)
        opt.band, opt.resampled = "none", opt.interval == "bootstrap"
    _roc.resample(x, refit, n, cl, opt)
    return x


def _validated(x, named, models, values, own, fit, d, time, c, cause, method, folds, B, weights, cluster, opt):
    """The AUC of assess(validation = ): refitting by the function given in fit, or from the stored calls of the models."""
    if d is None:
        raise InvalidInputError("validation by refitting needs data (data = ): the training sets are rows of it")
    labels, ts = x.labels, x.times
    if fit is not None:
        fits = by_source(fit, labels, "fit", callable)
    else:
        fits = {k: _refit.refitting(m, k, values[k], d, ts, cause, own[k]) for k, m in models.items() if getattr(m, "_call", None)}
    if not any(fits.values()):
        raise InvalidInputError(f'validation = "{method}" needs fit = function(data), which fits the model to a training set and returns a model (or a dict of such functions with the names of '
                                "the sources)")
    v = _refit.validate(fits, named, values, own, dict.fromkeys(labels), d, time, c, ts, cause, method, folds, B, opt.seed, 10, x.level, weights, cluster, ["auc"], {})
    t = v["table"]
    if opt.partial is not None:
        x.notes.append("validation refers to the AUC only, not to the partial area")
    x.notes += [v["info"], *(k for k in v["notes"] if "Brier" not in k)]
    return {k: t[c] for k, c in (("source", "source"), ("time", "time"), ("auc", "auc"), ("auc_validated", "auc_validated"), ("optimism", "optimism_auc")) if c in t}


# ---------------------------------------------------------------------------------------------- incident cases
def _markers(named, definition, time, status, data, cause):
    """The outcome and one value of every predictor per subject, for a definition that needs that."""
    if any(isinstance(v, SurvXRisk) for v in named.values()):
        raise InvalidInputError(f'definition = "{definition}" needs one value of the marker per subject, not risks by times: give the score (for example a linear predictor) as a numeric vector')
    models = _models_of(named)
    tm, c, d, left, late = subjects(models, time, status, data)
    values = []
    for k, v in named.items():
        if not isinstance(v, np.ndarray):
            v, _ = score_of(models[k], None, d, cause, len(tm))
            if v is None:
                raise InvalidInputError(f'{k}: definition = "{definition}" needs one value of the marker per subject; the linear predictor is taken from cox(), fg() and Cox csc() fits (and the '
                                        "models of lifelines and scikit-survival) with data. Give the score as a numeric vector")
        values.append(_complete(k, v, len(tm)))
    return tm, c, d, left, late, values, bool(models)


def _without_error(definition, opt):
    return [] if opt.interval == "bootstrap" else [f'no standard error or confidence interval is computed for definition = "{definition}"; interval = "bootstrap" gives them']


def _incident(named, time, status, data, times, cause, estimator, span, level, weights, opt, entry, tau):
    """Incident cases and dynamic controls (Heagerty and Zheng 2005; competing risks: Saha and Heagerty 2010)."""
    cause = 1 if cause is None else whole(cause, "cause", 1)
    tm, c, d, left, late, values, modelled = _markers(named, "incident", time, status, data, cause)
    n, labels, M = len(tm), list(named), len(named)
    if not (c == cause).any():
        raise InvalidInputError(f"no subject has the cause {cause} in the data")
    competing = bool(((c > 0) & (c != cause)).any())
    w, _ = _design(weights, None, n, "roc_curve", d)
    if entry is not None:
        late = numeric_vector(column(entry, d, "entry"), "entry")
        if len(late) != n or not np.isfinite(late).all() or (late < 0).any() or (late >= tm).any():
            raise InvalidInputError("entry must hold one non-negative entry time per subject, smaller than the follow-up time")
        late = np.ascontiguousarray(late)
    ts = _positive_times(times, lambda: _quartiles(tm[c == cause]))
    tau = _core.reduce(_core.MAX, tm[c == cause]) if tau is None else tau
    notes = _left_note(left) + _without_error("incident", opt)
    _beyond(ts, tm, notes)
    if modelled:
        notes.append("the marker of a model is its linear predictor")
    if late is not None:
        notes.append("delayed entry: a subject is in the risk sets after its entry time")
    if w is not None:
        notes.append("case weights: every risk-set count is a sum of weights (an extension of the cited estimators)")
    if competing:
        notes.append("competing events present: cause-specific hazard for the cases, controls free of every cause (Saha and Heagerty 2010); no concordance index")
    r = _roc.incident(late, tm, c, cause, values, w, estimator, span, tau, ts)
    auc, compare = _roc.area_tables(r.auc, np.full(M * M * len(ts), np.nan), labels, ts, level)
    x = _roc.analysis(kind="incident", curves=_roc.curve_table(r, labels, ts), auc=auc, compare=compare, labels=labels, times=ts, cause=cause, n=n, events=_event_counts(tm, c, cause, ts, w),
                      estimator=estimator, span=span, level=level, notes=notes, interval=opt.interval, removed=left,
                      auct={"source": np.repeat(_roc.objects(labels), len(r.etime)), "time": np.tile(r.etime, M), "auc": r.eauc.reshape(-1), "coef": r.egamma.reshape(-1)},
                      concordance=None if competing else {"source": _roc.objects(labels), "tau": np.full(M, tau), "concordance": r.conc})
    _missing_curves(x, "no curve where the risk set has no case or no control set, or the coefficient cannot be estimated")
    if not competing and np.isnan(r.conc).any():
        notes.append(f"no concordance index: no event time up to tau = {text(tau)} has a weight")
    if np.isnan(r.eauc).any():
        notes.append("AUC(t) is missing at some event times; the concordance index uses the other times")
    return _finish(x, opt, n, lambda i: _roc.incident(_some(late, i), tm[i], c[i], cause, [v[i] for v in values], _some(w, i), estimator, span, tau, ts, all_times=False))


def _finish(x, opt, n, refit):
    x.cutoffs = _roc.cutoffs(x, opt, math.nan)
    if opt.partial is not None:
        _roc.add_partial(x, opt)
    _roc.resample(x, refit, n, None, opt, math.nan)
    return x


def _static(named, time, status, data, times, cause, level, weights, opt, how):
    """Incident cases and static controls: binary regression of the ROC curve (Cai et al. 2003)."""
    if cause is not None and cause != 1:
        raise InvalidInputError('definition = "static" is defined for one event type: cause cannot be chosen')
    tm, c, d, left, late, values, modelled = _markers(named, "static", time, status, data, 1)
    n, labels, M, tau = len(tm), list(named), len(named), how["tau"]
    if (c > 1).any():
        raise InvalidInputError('definition = "static" is defined for one event type (Cai et al. 2003), but the data have competing events; use definition = "cumulative" or "incident"')
    if late is not None:
        raise InvalidInputError('definition = "static" has no version for delayed entry, with which the model was fitted; use definition = "incident"')
    w, _ = _design(weights, None, n, "roc_curve", d)
    used = np.ones(n, dtype=bool) if w is None else w > 0
    event = (c == 1) & (tm <= tau) & used
    if not event.any():
        raise InvalidInputError("no subject has an event up to tau: there is no case")
    if not ((tm > tau) & used).any():
        raise InvalidInputError("no subject is event free and under observation after tau: there is no control; choose a smaller tau")
    if how["basis"] == "log" and (tm[event] <= 0).any():
        raise InvalidInputError('basis = "log" needs positive event times; use basis = "linear"')
    ts = _positive_times(times, lambda: _quartiles(tm[event]))
    if (ts > tau).any():
        raise InvalidInputError("times must be positive numbers not larger than tau")
    r = _roc.static(tm, c, values, w, how, ts)
    auc, compare = _roc.area_tables(r.auc, np.full(M * M * len(ts), np.nan), labels, ts, level)
    term, degree = "log(time)" if how["basis"] == "log" else "time", how["degree"]
    baseline = []
    for s, v in enumerate(values):
        thr = np.unique(v[used])[::-1]
        baseline.append({"source": np.full(len(thr), labels[s], dtype=object), "threshold": thr, "h": r.base[s * n:s * n + len(thr)]})
    notes = _left_note(left) + _without_error("static", opt)
    if modelled:
        notes.append("the marker of a model is its linear predictor")
    if w is not None:
        notes.append("case weights: every count is a sum of weights (an extension of the cited estimator)")
    ne = len(r.etime)
    x = _roc.analysis(kind="static", curves=_roc.curve_table(r, labels, ts), auc=auc, compare=compare, labels=labels, times=ts, cause=1, n=n, events=_event_counts(tm, c, 1, ts, w),
                      estimator="regression", controls="static", level=level, censoring=how, notes=notes, interval=opt.interval, removed=left, baseline=_roc.joined(baseline),
                      auct={"source": np.repeat(_roc.objects(labels), ne), "time": np.tile(r.etime, M), "auc": r.eauc.reshape(-1), "coef": np.full(ne * M, np.nan)},
                      coefficients={"source": np.repeat(_roc.objects(labels), degree), "term": _roc.objects([term, f"{term}^2", f"{term}^3"][:degree] * M), "estimate": r.coef})
    return _finish(x, opt, n, lambda i: _roc.static(tm[i], c[i], [v[i] for v in values], _some(w, i), how, ts, all_times=False))


# ---------------------------------------------------------------------------------------------- a binary outcome
def _binary(named, outcome, data, weights, cluster, level, opt):
    """The curves of a binary outcome (DeLong et al. 1988), empirical or smoothed."""
    y, labels = cases(outcome, data), list(named)
    n, M = len(y), len(labels)
    for k, v in named.items():
        if len(v) != n:
            raise InvalidInputError(f"{k}: the marker has {len(v)} values but the outcome has {n}")
        if not np.isfinite(v).all():
            raise InvalidInputError(f"{k}: the marker has missing or infinite values")
    w, cl = _design(weights, cluster, n, "roc_curve", data)
    used = np.ones(n, dtype=bool) if w is None else w > 0
    if not ((y == 1) & used).any() or not ((y == 0) & used).any():
        raise InvalidInputError("the outcome needs at least one case and one control")
    X, once, events = np.column_stack(list(named.values())), np.array([np.nan]), int(np.count_nonzero(y))
    frame = dict(kind="binary", labels=labels, times=np.empty(0), cause=1, n=n, events=events, level=level, interval=opt.interval, data={"y": y, "x": X, "weights": w, "cluster": cl})
    e = _roc.binary(y, X, w, cl)
    if opt.smooth != "none":
        return _smooth(frame, y, X, e, cl, opt)
    # the predictive values: a binary outcome is an uncensored outcome observed at one time (cases at time 1, controls after time 2)
    v = _roc.cumulative(np.where(y == 1, 1.0, 3.0), y, 1, [k.reshape(-1, 1) for k in X.T], np.array([2.0]), weights=w)
    auc, compare = _roc.area_tables(e.auc, e.cov, labels, once, level)
    x = _roc.analysis(**frame, curves=_roc.curve_table(v, labels, once), auc=auc, compare=compare, estimator="empirical", notes=_design_notes(w, cl, "ipcw", opt.interval))
    x.cutoffs = _roc.cutoffs(x, opt, e.prevalence, e.counts)
    if opt.partial is not None:
        _roc.add_partial(x, opt)
    _roc.model_cutoffs(x, y, X, e.prevalence, opt)
    if opt.test != "none":
        _roc.venkatraman_pairs(x, y, X, opt.B, opt.seed)
    _roc.resample(x, lambda i: _roc.binary(y[i], X[i], _some(w, i)), n, cl, opt)
    _roc.bagged(x, y, X, w, e.prevalence)
    return x


def _smooth(frame, y, X, e, cluster, opt):
    labels, level, how, once = frame["labels"], frame["level"], opt.smooth, np.array([np.nan])
    M, normal = len(labels), how == "binormal"
    r = _roc.smoothed(y, X, labels, how, opt.adjust, level)
    auc, compare = _roc.area_tables(r.auc, np.zeros(M * M), labels, once, level)
    auc.update(zip(("se", "lower", "upper"), r.par[:, 1:4].T.copy()))
    if compare is not None:
        compare.update({k: np.full(len(compare["diff"]), np.nan) for k in ("se", "lower", "upper", "p")})
    each = [(s, slice(int(m))) for s, m in enumerate(e.m)]
    empirical = _roc.joined([{"source": np.full(int(e.m[s]), labels[s], dtype=object), "sensitivity": e.sens[s][k], "specificity": e.spec[s][k]} for s, k in each])
    a, b, sa, sb = r.par[:, 4:].T.copy()
    table = Table({"source": _roc.objects(labels), **({"a": a, "a_se": sa, "b": b, "b_se": sb} if normal else {"bandwidth_controls": a, "bandwidth_cases": b}), "empirical_auc": e.auc})
    shape = "" if opt.adjust == 1 else f" times {text(opt.adjust)}"
    notes = (["binormal curves by maximum likelihood (Metz et al. 1998): the model holds after some increasing transformation of the predictor; a cut-off has no value on the scale of the "
              "predictor", *(["standard errors of the area: inverse of the expected information and the delta method"] if opt.interval == "if" else [])] if normal else
             [f"kernel-smoothed curves, biweight kernel, bandwidth 0.9 min(SD, IQR/1.34) n^(-1/5) of each group{shape} (Zou et al. 1997)",
              "the kernel area can lie below the empirical area for a skewed predictor (Zou et al. 1997, sec. 7): compare the two, or transform the predictor first",
              *(["standard error of the area: that of the empirical area (DeLong et al. 1988), interval on the scale -log(1 - AUC) (Zou et al. 1997)"] if opt.interval == "if" else [])])
    if M > 1 and opt.interval != "bootstrap":
        notes.append('no standard error or test is computed for the difference of smoothed areas; interval = "bootstrap" gives them')
    if cluster is not None and opt.interval != "bootstrap":
        notes.append('clustered data: no standard error is computed; interval = "bootstrap" resamples whole clusters')
    x = _roc.analysis(**frame, curves=_roc.curve_table(r, labels, once), auc=auc, compare=compare, estimator=how, notes=notes, empirical=empirical,
                      smooth={"method": how, "adjust": opt.adjust, "table": table})
    x.cutoffs = _roc.cutoffs(x, opt, r.prevalence)
    if opt.thresholds is not None:
        given = []
        for s, k in enumerate(labels):
            q, m = _roc.kernel_points(y, X[:, s], opt.adjust, level, opt.thresholds), len(opt.thresholds)
            given.append({"source": np.full(m, k, dtype=object), "time": np.full(m, np.nan), "criterion": np.full(m, "threshold", dtype=object), "threshold": opt.thresholds,
                          **dict(zip(("sensitivity", "specificity", "ppv", "npv"), q[:, :4].T))})
        x.cutoffs = _roc.joined([*([x.cutoffs] if x.cutoffs else []), *given])
    if opt.partial is not None:
        _roc.add_partial(x, opt)
    _roc.resample(x, lambda i: _roc.smoothed(y[i], X[i], labels, how, opt.adjust, level), x.n, cluster, opt)
    if how == "kernel" and cluster is None and opt.interval != "none":
        _roc.kernel_intervals(x, y, X, opt)
    return x
