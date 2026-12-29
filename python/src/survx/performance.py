"""cindex() and decision_curve(): ports of r/R/assess.R (ranking over the whole follow-up, and the use of predicted risks for decisions)."""
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._rvalues import column_names, is_data
from ._lib import lib
from ._plot._figure import GREY, figure
from ._result import Result
from ._risk import MODELS, Rows, complete, outcome, predicted_risk, refuse, refuse_entry, refuse_interval, risk_forest
from ._validate import numeric_vector, scalar, status_cause, whole
from .binjoint import BinRegJointFit
from .binreg import BinRegFit
from .cox import CoxFit
from .metrics import _design, _level
from .methods import upper_quantile
from .pseudo import PseudoGLMFit
from .results import Table

ALL, NONE = "treat all", "treat none"
READING = "A model helps at a threshold where its net benefit is above both 'treat all' and 'treat none'."


def _is_vector(x):
    """One number for each subject: a list, an array or a column with one dimension."""
    return isinstance(x, (list, tuple, np.ndarray)) and np.ndim(x) == 1 or hasattr(x, "to_numpy") and getattr(x, "ndim", len(getattr(x, "shape", ()))) == 1


def _outcome_codes(fn, time, status):
    """Times and status codes of the subjects, checked (.sx_check_outcome)."""
    tm = numeric_vector(time, f"{fn}: time")
    if not len(tm) or not np.isfinite(tm).all() or (tm < 0).any():
        raise InvalidInputError(f"{fn}: time must be non-negative finite numbers without missing values, one per subject")
    try:
        return tm, status_cause(status, "status", len(tm))
    except InvalidTypeError:
        raise
    except InvalidInputError:
        raise InvalidInputError(f"{fn}: status must be whole numbers, 0 for censored, one for each element of time ({len(tm)}), without missing values") from None


# ------------------------------------------------------------------------------------------------------------- concordance
class SurvXConcordance(Result):
    """The result of :func:`cindex`. Attributes: ``concordance``, ``se``, ``lower``, ``upper``, ``counts`` (weighted numbers of ``concordant``, ``discordant``
    and ``tied`` pairs, and the number of comparable ``pairs``), ``dfbeta`` (the jackknife influence of every subject), ``method``, ``tau``, ``cause``,
    ``level``, ``tied_censoring``, ``competing`` (whether there are competing events) and ``n``."""
    _r_class = "SurvXConcordance"
    _slots = ("concordance", "se", "lower", "upper", "counts", "dfbeta", "method", "tau", "cause", "level", "tied_censoring", "competing", "n")

    def _undefined_text(self, generic):
        if generic == "plot":
            return ("plot() is not defined for an object of class 'SurvXConcordance', which is one number with its interval; use print(), or plot() of roc_curve() "
                    "for the discrimination at a time")
        return super()._undefined_text(generic)

    def _method_keys(self):
        from ._references import TOPICS
        return TOPICS["cindex"]

    def nobs(self):
        """The number of subjects."""
        return self.n

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    def to_frame(self):
        """One row with the index, its standard error and interval, as a pandas data frame."""
        return Table({"concordance": [self.concordance], "se": [self.se], "lower": [self.lower], "upper": [self.upper], "pairs": [self.counts["pairs"]], "n": [self.n],
                      "method": [self.method], "cause": [self.cause]}).to_frame()

    def __repr__(self):
        uno, f4 = self.method == "uno", lambda v: _render.num([v], 4)[0] if math.isfinite(v) else "NA"
        head = "Uno's concordance index" if uno else "Harrell's concordance index"
        if self.competing:
            head += f" for cause {self.cause} with competing risks (Wolbers et al. {2014 if uno else 2009})"
        if math.isfinite(self.tau):
            head += f", events up to time {fmt.format_real([self.tau])[0]}"
        out = [head]
        if self.tied_censoring == "exclude":
            out.append("  pairs with a control censored at the case's time are left out (Wolbers et al. 2014, eq. 3.4)")
        pairs = self.counts["pairs"]
        return "\n".join([*out, f"  C = {f4(self.concordance)} (se {f4(self.se)}), {_render.pct(self.level)} interval {f4(self.lower)} to {f4(self.upper)}",
                          f"  {_grouped(pairs)} comparable pairs; n = {self.n}",
                          "  C ranks over the whole follow-up; to compare predicted risks at a time use auc_t() and brier_score()."])


def _grouped(v):
    """format(v, big.mark = ",")."""
    whole_part, dot, rest = fmt.format_real([v])[0].partition(".")
    return (f"{int(whole_part):,}" if whole_part.isdigit() else whole_part) + dot + rest


def _score_of(fit, newdata, cause, times):
    """The risk score of a fitted model with the outcome it is compared with, and the rows of newdata used: the linear predictor of a Cox model, else
    the predicted risk at one time (.cindex_score)."""
    if getattr(fit, "_landmark", None):
        refuse(fit, cause)
    risk_forest(fit, "cindex: ")
    refuse_interval("cindex", fit)
    keep = None
    if newdata is None:
        time, status = fit.time, fit.status
        refuse_entry("cindex", getattr(fit, "entry", None))
    else:
        keep = complete([fit], newdata)
        if not keep.any():
            raise InvalidInputError("cindex: every row of newdata has a missing value in a variable of the model")
        newdata = newdata if keep.all() else Rows(newdata, keep)
        time, status = outcome("cindex", fit, newdata)
    if isinstance(fit, CoxFit) and fit.tt is None:
        return np.asarray(fit.predict(newdata, type="lp")), time, status, newdata, keep
    if times is None:                            # a model of one time has its score there; every other model at the median follow-up time
        times = fit.horizon if isinstance(fit, BinRegFit) else fit.times[-1] if isinstance(fit, BinRegJointFit) else fit.times if isinstance(fit, PseudoGLMFit) and len(fit.times) == 1 else _core.quantile(time, [0.5])
    t = np.atleast_1d(np.asarray(times, dtype=np.float64))
    if len(t) != 1:
        raise InvalidInputError("cindex: times must be one time")
    return predicted_risk(fit, newdata, t, cause)[:, 0], time, status, newdata, keep


@public(method=("harrell", "uno"), tied_censoring=("control", "exclude"))
def cindex(object, time=None, status=None, newdata=None, cause=1, method="harrell", tau=math.inf, times=None, level=0.95, weights=None, cluster=None,
           tied_censoring="control"):
    """Concordance index.

    Harrell's concordance index C of a risk score and Uno's version with inverse probability of censoring weights; with competing risks, the C index of one
    cause of Wolbers et al. (2009) and its weighted version (Wolbers et al. 2014). Without competing events these are exactly Harrell's and Uno's.

    Use it to describe how well a score that does not change with time ranks the subjects by the time of their event, over the whole follow-up. Do not use it
    to compare models that predict the risk by a fixed time: it is not a proper measure for such risks (Blanche, Kattan and Gerds 2019), so a wrong model can
    have a higher C. For that use :func:`auc_t` and :func:`brier_score`.

    Parameters
    ----------
    object : fit or array_like
        A fitted model, or a numeric risk score, one value per subject; a higher score means an earlier event.
    time, status : array_like
        Follow-up time and status (0 = censored, 1..K = cause) with a numeric score. Not given with a fitted model, which is evaluated on the outcome of its own
        data or of `newdata`.
    newdata : data frame or dict of columns, optional
        For a fitted model: data on which C is computed, with the variables of the outcome. Rows with a missing value in a variable of the model are left out,
        with their weights and clusters. None: the data of the fit.
    cause : int
        Cause of interest.
    method : {"harrell", "uno"}
        "harrell": every comparable pair has weight 1. "uno": inverse probability of censoring weights from the Kaplan-Meier estimate G of the censoring
        distribution: 1/G(T_i-)^2 for a pair whose control is still event-free at the time T_i of the case, and 1/(G(T_i-) G(T_j-)) for a control that failed
        from a competing cause at T_j <= T_i.
    tau : float
        Only events up to `tau` define comparable pairs (Uno et al. 2011 recommend a time at which follow-up is still adequate); inf: all.
    times : float, optional
        For a model without a linear predictor for the cause (every model but :func:`cox`) the score is the predicted risk at this one time; None: the median
        follow-up time, or the time of the fit for :func:`cifreg_binom` and :func:`pseudo_glm` at one time. No effect for a Cox model; refused with a numeric score.
    level : float
        Confidence level.
    weights, cluster : array_like or str, optional
        Case weights, and clusters of dependent subjects: one value per subject, or the name of a column of `newdata`. The weight of a pair is multiplied by the
        weights of both subjects, as in the data set in which every subject is repeated; with clusters the standard error sums the jackknife influences
        within clusters.
    tied_censoring : {"control", "exclude"}
        A subject censored at the time of a case: "control" compares it with the case (it was event-free then); "exclude" leaves the pair out, as the estimators
        of Wolbers et al. (2014), eqs. (3.2) and (3.4). Both agree when no censoring time equals an event time of the cause.

    Returns
    -------
    SurvXConcordance
        With ``concordance``, ``se``, ``lower``, ``upper``, ``counts``, ``dfbeta``, ``n`` and ``to_frame()``. The index is missing when no pair is comparable: no
        event of the cause, or `tau` before the first event.

    Notes
    -----
    A pair (i, j) is comparable when i has the event of interest at T_i <= tau and j is known to be event-free at T_i, or failed from another cause at any time.
    Events of interest at the same time are not compared. Tied scores count one half. The standard error is the infinitesimal jackknife; with Uno's weights the
    estimation of G is ignored. 0.5 is no better than chance and 1 is perfect ranking; a value below 0.5 usually means that the score has the wrong
    sign. Data with delayed entry and interval-censored times are refused. Sources: ``sx_references("cindex")``.

    See Also
    --------
    auc_t, brier_score, decision_curve

    Examples
    --------
    >>> import survx
    >>> survx.cindex([3, 2, 1, 0], time=[1, 2, 3, 4], status=[1, 1, 0, 1]).concordance
    1.0
    """
    keep = None
    if _is_vector(object):
        score = numeric_vector(object, "cindex: the score")
        if time is None or status is None:
            raise InvalidInputError("cindex: give time and status with a numeric score")
        tm, c = _outcome_codes("cindex", time, status)
        if len(score) != len(tm):
            raise InvalidInputError(f"cindex: the score has {len(score)} values but time has {len(tm)}; give one value per subject")
        if newdata is not None or times is not None:
            raise InvalidInputError("cindex: newdata and times are used with a fitted model; a numeric score is already one value per subject, with time and status of the "
                                    "same subjects")
    else:
        if times is not None and not (np.asarray(times, dtype=np.float64) > 0).all():
            raise InvalidInputError("cindex: times must be positive")
        if not isinstance(object, MODELS):
            raise InvalidTypeError(f"cindex() takes a fitted model (cox, fg, csc, directcif, ...) or a numeric score with time and status; an object of class "
                                   f"'{type(object).__name__}' gives no risk score for each subject (for predicted risks given as numbers use "
                                   "assess(risk_input(matrix, times = ), time = , status = , data = ))")
        if time is not None or status is not None:
            raise InvalidInputError("cindex: time and status belong to a numeric score; a fitted model is evaluated on the outcome of its own data, or on that of newdata")
        score, tm, c, newdata, keep = _score_of(object, newdata, int(cause), times)
    n = len(tm)
    if keep is not None:                                         # weights and clusters of all rows of newdata follow the rows used
        weights, cluster = (np.asarray(v)[keep] if v is not None and not isinstance(v, str) and np.size(v) == len(keep) else v for v in (weights, cluster))
    lost = int(np.count_nonzero(~np.isfinite(score)))
    if lost:
        raise InvalidInputError(f"cindex: the score is missing or infinite for {lost} of {n} subjects; remove them (from score, time and status) first")
    w, cl = _design(weights, cluster, n, "cindex", newdata)
    lv, limit = _level(level), scalar(tau, "tau")
    out, influence = np.empty(8), np.empty(n)
    check(lib.sc_concordance(n, np.ascontiguousarray(tm), np.ascontiguousarray(c), int(cause), np.ascontiguousarray(score), limit,
                             int(method == "uno") + 2 * int(tied_censoring == "exclude"), upper_quantile(lv), out, influence, None, w, cl), "cindex")
    v = out.tolist()
    return SurvXConcordance(concordance=v[0], se=v[1], lower=v[6], upper=v[7], counts=dict(zip(("concordant", "discordant", "tied", "pairs"), v[2:6])),
                            dfbeta=influence, method=method, tau=limit, cause=int(cause), level=lv, tied_censoring=tied_censoring,
                            competing=bool(((c > 0) & (c != int(cause))).any()), n=n)


# ------------------------------------------------------------------------------------------------------------- decision curves
class DecisionCurve(Result):
    """The result of :func:`decision_curve`. Attributes: ``table`` (model, threshold, net_benefit, with the rows of "treat all" and "treat none"), ``t``,
    ``cause`` and ``n``."""
    _r_class = "DecisionCurve"
    _slots = ("table", "t", "cause", "n")

    def _method_keys(self):
        from ._references import TOPICS
        return TOPICS["decision_curve"]

    def nobs(self):
        """The number of subjects."""
        return self.n

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    def to_frame(self):
        """The table as a pandas data frame."""
        return self.table.to_frame()

    def _curves(self):
        """name -> net benefit at the thresholds, in the order of the table; and the thresholds."""
        names = self.table["model"]
        each = {k: self.table["net_benefit"][names == k] for k in dict.fromkeys(names.tolist())}
        return each, self.table["threshold"][names == NONE]

    def __repr__(self):
        each, p = self._curves()
        m = len(p)
        shown = np.unique(np.asarray(_ew.ew(_ew.ROUND, _core.seq(1, m, min(m, 8)))).astype(int)) - 1
        cells = {"threshold": fmt.format_real(p[shown]), **{k: _render.num(v[shown], 4) for k, v in each.items()}}
        where = "" if np.isnan(self.t) else f" at time {fmt.format_real([self.t])[0]}"                      # no time: a binary outcome (assess(outcome=...))
        return "\n".join([f"Decision curve: net benefit{where} ({'' if np.isnan(self.t) else f'cause {self.cause}; '}n = {self.n})", *_render.table_lines(cells), READING])

    @figure(omit=("interval", "shade"))
    def plot(self, d, grid=False):
        """Net benefit against the risk threshold.

        Parameters
        ----------
        grid : bool
            Light grid lines.
        reference : bool
            The two default strategies "treat all" and "treat none".
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`. The vertical axis runs from a little below 0 to the largest net benefit: the curve of "treat all" falls
            without limit and is cut there.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        return self._draw(d, grid)

    def _draw(self, d, grid):
        each, p = self._curves()
        models = [k for k in each if k not in (ALL, NONE)]
        d.texts(title="Decision curve" if np.isnan(self.t) else f"Decision curve at time {fmt.format_real([self.t])[0]}", subtitle="Net benefit against the risk threshold, with the two default strategies"
                if d.on("reference") else "Net benefit against the risk threshold", xlab="Risk threshold", ylab="Net benefit", caption="How to read: " + READING[0].lower() + READING[1:])
        d.series(models)
        ax, = d.panels()
        if grid:
            ax.grid(color="#E6E6E6", linewidth=0.6)
            ax.set_axisbelow(True)
        if d.on("reference"):
            d.entries[ALL], = ax.plot(p, each[ALL], color=GREY, linewidth=1.0, linestyle=(0, (4, 3)), zorder=1.5)
            d.entries[NONE] = ax.axhline(0, color="#333333", linewidth=0.9, zorder=1.4)
        for i, k in enumerate(models):
            d.line(ax, i, p, each[k])
        top = max(_core.reduce(_core.MAX, self.table["net_benefit"]), 0.01)
        if d.scale["y"] != "log":
            ax.set_ylim(-0.05 * top, 1.05 * top)
        return self.table


def _sources(risks):
    """The sources by name: one model or one vector of risks, or several with names (.decision_curve)."""
    if hasattr(risks, "columns") and is_data(risks):                         # a data frame: one source for every column
        named = {str(k): risks[k] for k in column_names(risks)}
    elif isinstance(risks, dict):
        named = dict(risks)
    elif isinstance(risks, (list, tuple)) and not all(np.isscalar(v) or v is None for v in risks):
        named = {f"model {i + 1}": v for i, v in enumerate(risks)}
    else:
        named = {"model": risks}
    if not named or any(not isinstance(k, str) or not k for k in named):
        raise InvalidInputError("decision_curve: risks must be a model or numeric risks, or a dict of them by name")
    if ALL in named or NONE in named:
        raise InvalidInputError(f'decision_curve: "{ALL}" and "{NONE}" are the names of the two default strategies; give the model another name')
    for k, v in named.items():
        if not _is_vector(v) and not isinstance(v, MODELS):
            raise InvalidTypeError(f"decision_curve: {k} is an object of class '{type(v).__name__}', which predicts no risk for each subject; give a regression model "
                                   "(cox, fg, csc, directcif, ...) or a numeric vector of risks")
    return {k: numeric_vector(v, f"decision_curve: the risks of {k}") if _is_vector(v) else v for k, v in named.items()}


def risk_thresholds(v, fn):
    """The risk thresholds in increasing order, each once; None: 0, 0.01, ..., 0.5."""
    p = _core.seq(0, 0.5, 51) if v is None else np.unique(numeric_vector(np.atleast_1d(v) if np.isscalar(v) else v, "thresholds"))
    if not len(p) or not np.isfinite(p).all() or (p < 0).any() or (p >= 1).any():
        raise InvalidInputError(f"{fn}: thresholds must be numbers in [0, 1)")
    return p


@public()
def decision_curve(risks, time=None, status=None, data=None, *, t, cause=1, thresholds=None, weights=None):
    """Decision curve analysis.

    Net benefit of deciding by predicted risks at a time horizon, against treating everybody or nobody, over a range of risk thresholds (Vickers and Elkin 2006),
    with right censoring and competing risks (Vickers et al. 2008).

    Use it when the question is whether deciding by a model (treat, screen, refer) would do more good than harm at the thresholds that matter for the decision.
    It does not measure the effect of the treatment itself.

    Parameters
    ----------
    risks : fit, array_like, dict or data frame
        Predicted risks of the cause by `t`, one per subject, or a fitted model that predicts them for `data`; several as a dict from names to either, or as a data
        frame with one column for each source. The names must differ from "treat all" and "treat none".
    time, status : array_like, optional
        Follow-up time and status (0 = censored, 1..K = cause). They may be left out with a fitted model and `data`: they are then read by the formula of the
        first model, and the rows with a missing value in a variable of any of the models are left out for every source.
    data : data frame or dict of columns, optional
        Data for the predictions of fitted models; None: the data of each fit.
    t : float
        The time horizon (given by name).
    cause : int
        Cause of interest.
    thresholds : array_like, optional
        Risk thresholds in [0, 1), put in increasing order, repeated values used once; None: 0, 0.01, ..., 0.5.
    weights : array_like or str, optional
        Case weights, one per subject, or the name of a column of `data`.

    Returns
    -------
    DecisionCurve
        With ``table``, ``to_frame()`` and ``plot()``.

    Notes
    -----
    Treating the subjects whose predicted risk is at least p has net benefit pi_p F_p(t) - pi_p (1 - F_p(t)) p / (1 - p), with pi_p the share of subjects above the
    threshold and F_p(t) the Kaplan-Meier (Aalen-Johansen) risk of the cause by t among them. A net benefit of 0.05 means the same as finding 5 more true cases per
    100 subjects with no false positives. Look only at the thresholds a decision maker would use. When the follow-up of the few subjects above a high threshold
    ends before t, their estimate at the last time is used: read the curve only where enough subjects are above the threshold. Delayed entry is refused. Sources:
    ``sx_references("decision_curve")``.

    See Also
    --------
    brier_score, auc_t, calibration

    Examples
    --------
    >>> import survx
    >>> dc = survx.decision_curve([0.9, 0.7, 0.4, 0.2], [1, 2, 3, 4], [1, 1, 0, 1], t=2.5, thresholds=[0.1, 0.5])
    >>> dc.table["net_benefit"].round(3).tolist()
    [0.444, 0.5, 0.444, 0.0, 0.0, 0.0]
    """
    named, tt = _sources(risks), scalar(t, "t")
    if not tt > 0:
        raise InvalidInputError("decision_curve: t must be one positive finite time")
    p = risk_thresholds(thresholds, "decision_curve")
    interest = whole(cause, "cause", 1)
    fits = [v for v in named.values() if isinstance(v, MODELS)]
    for f in fits:
        refuse(f, interest)
    if (time is None) != (status is None):
        raise InvalidInputError("decision_curve: give both time and status, or neither (the outcome is then that of the models in data)")
    if time is None:
        if not fits or data is None:
            raise InvalidInputError("decision_curve: give time and status, or fitted models with data")
        keep = complete(fits, data)
        if not keep.any():
            raise InvalidInputError("decision_curve: every row of data has a missing value in a variable of the models")
        if not keep.all():
            data = Rows(data, keep)
            if weights is not None and not isinstance(weights, str) and np.size(weights) == len(keep):
                weights = np.asarray(weights)[keep]
            named = {k: v[keep] if isinstance(v, np.ndarray) and len(v) == len(keep) else v for k, v in named.items()}
        time, status = outcome("decision_curve", fits[0], data)
    tm, c = _outcome_codes("decision_curve", time, status)
    n, m = len(tm), len(p)
    w, _ = _design(weights, None, n, "decision_curve", data)
    last = _core.reduce(_core.MAX, tm)
    if tt > last:
        a, b = (fmt.format_real([v], trim=True)[0] for v in (tt, last))
        warn(f"decision_curve(): t = {a} is beyond the last observed time ({b}): no subject is under observation there and the value cannot be interpreted")
    benefit, everybody = [], np.empty(m)
    for k, v in named.items():
        risk = v if isinstance(v, np.ndarray) else predicted_risk(v, data, tt, interest)[:, 0]
        if len(risk) != n or not np.isfinite(risk).all() or (risk < 0).any() or (risk > 1).any():
            raise InvalidInputError(f"decision_curve: the risks of {k} must be probabilities in [0, 1], one per subject")
        nb = np.empty(m)
        check(lib.sc_net_benefit(n, tm, c, interest, np.ascontiguousarray(risk), tt, m, p, nb, everybody, w), "decision_curve")
        benefit.append(nb)
    names = [*named, ALL, NONE]
    table = Table({"model": np.repeat(np.array(names, dtype=object), m), "threshold": np.tile(p, len(names)), "net_benefit": np.concatenate([*benefit, everybody, np.zeros(m)])})
    return DecisionCurve(table=table, t=tt, cause=interest, n=n)
