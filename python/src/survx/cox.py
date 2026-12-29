"""cox() and tt_effect(): ports of r/R/cox.R, with the methods of CoxFit of r/R/zz-output.R and r/R/diagnostics.R."""
import ctypes
import inspect

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._formula import Frame, sx_frame, sx_new_offset, sx_new_strata, sx_new_x
from ._lib import lib
from ._marshal import FitInfo
from ._models import (OFFSET_ONLY, SurvXFit, codes_of, complete_rows, concordance_line, design_keys, design_lines, effect_lines, reading_lines, single_cause, status_lines,
                      test_text, time_columns)
from ._plot._curves import axes_of_time, group_names
from ._plot._figure import figure
from ._rvalues import Char, Factor, Matrix
from ._settings import Record
from ._sim_method import simulator
from ._validate import numeric_vector
from .methods import estimates, upper_quantile
from .nonparametric import _call_text
from .results import NamedMatrix, NamedVector, Table

RESIDUALS = ("martingale", "deviance", "coxsnell", "schoenfeld", "scaledsch", "dfbeta", "dfbetas")
MAX_SPLIT = 5e7                              # rows above which the data of a tt() model are not made


# ---------------------------------------------------------------------------------------------- calls of the core
class Rows:
    """The rows of a Cox-type fit in the order of the arguments of the core; what is None is absent."""

    def __init__(self, time, status, X, entry=None, strata=None, weights=None, offset=None, ties="efron"):
        self.n, self.p = X.shape
        self.time, self.status, self.X, self.efron = time, status, np.ascontiguousarray(X), int(ties == "efron")
        self.entry, self.strata, self.weights, self.offset = entry, strata, weights, offset

    def args(self):
        return self.n, self.p, self.entry, self.time, self.status, self.strata, self.X, self.weights, self.offset, self.efron

    def fit(self, max_iter=50, tol=1e-10):
        beta, V, info = np.zeros(self.p), np.zeros(self.p * self.p), FitInfo()
        check(lib.sc_coxph_ext(*self.args(), int(max_iter), float(tol), beta, V, ctypes.byref(info)), "cox")
        return beta, V.reshape(self.p, self.p), info

    def score(self, beta):
        """Score residuals, one row per row of the data; their sum is the score."""
        U = np.empty(self.n * self.p)
        check(lib.sc_coxph_score(*self.args(), beta, U), "score residuals")
        return U.reshape(self.n, self.p)

    def robust(self, beta, V, cluster):
        """The variance V (sum_c U_c U_c') V of Lin and Wei (1989), U_c the score residuals summed over the rows of cluster c."""
        if not np.isfinite(V).all():
            return V
        U = self.score(beta)
        code, nc = (None, 0) if cluster is None else codes_of(cluster)
        out = np.empty(self.p * self.p)
        check(lib.sc_sandwich(self.n, self.p, U.reshape(-1), code, nc, np.ascontiguousarray(V).reshape(-1), out), "robust variance")
        return out.reshape(self.p, self.p)

    def baseline(self, beta):
        """The cumulative baseline hazard: times, values and stratum codes."""
        t, H, s, m = np.empty(self.n), np.empty(self.n), np.empty(self.n, dtype=np.int32), np.zeros(1, dtype=np.int32)
        check(lib.sc_coxph_ext_baseline(*self.args(), beta, None, t, H, s, m), "baseline hazard")
        k = int(m[0])
        return t[:k].copy(), H[:k].copy(), s[:k].copy()

    def residuals(self, beta, V, kind, colnames):
        if kind in ("dfbeta", "dfbetas"):
            out = np.empty(self.n * self.p)
            check(lib.sc_dfbeta(self.n, self.p, self.score(beta).reshape(-1), np.ascontiguousarray(V).reshape(-1), int(kind == "dfbetas"), out), "dfbeta")
            return NamedMatrix(out.reshape(self.n, self.p), None, colnames)
        mart, xbar = np.empty(self.n), np.empty(self.n * self.p)
        check(lib.sc_coxph_resid(*self.args(), beta, mart, xbar), "residuals")
        if kind == "martingale":
            return mart
        if kind in ("deviance", "coxsnell"):
            out = np.empty(self.n)
            check(lib.sc_hazard_residuals(self.n, mart, self.status, 3 if kind == "deviance" else 4, out), "residuals")
            return out
        ev = np.flatnonzero(self.status == 1)
        ev = ev[np.argsort(self.time[ev], kind="stable") if self.strata is None else np.lexsort((self.time[ev], self.strata[ev]))]
        S = np.atleast_1d(_ew.ew(_ew.SUB, self.X[ev].reshape(-1), xbar.reshape(self.n, self.p)[ev].reshape(-1)))
        if kind == "scaledsch":
            out = np.empty(len(S))
            check(lib.sc_scaled_schoenfeld(len(ev), self.p, S, np.ascontiguousarray(V).reshape(-1), beta, out), "scaled Schoenfeld residuals")
            S = out
        at = self.time[ev]
        return NamedMatrix(S.reshape(len(ev), self.p), fmt.format_real(at, trim=True), colnames, attrs={"time": at})


def step_by_stratum(base, times, strata):
    """The cumulative baseline hazard at the times: a vector, or one row per row of new data when there are strata."""
    t, H, s = base
    if strata is None:
        return _core.step_at(t, H, times, 0.0)
    out = np.zeros((len(strata), len(times)))
    for k in np.unique(strata):
        own = s == k
        if own.any():
            out[strata == k] = _core.step_at(t[own], H[own], times, 0.0)
    return out


def _labels(v):
    """The values of a cluster variable as an array."""
    return v.labels() if isinstance(v, Factor) else v.values if isinstance(v, Char) else v.values[:, 0] if isinstance(v, Matrix) else v


def light_frame(f):
    """The part of the model frame that predictions for new data need."""
    keep = ("X", "colnames", "assign", "terms", "xlevels", "contrasts", "kinds", "strata", "strata_levels", "strata_vars", "offset", "offset_terms")
    return Frame(**{k: getattr(f, k) for k in keep})


# ---------------------------------------------------------------------------------------------- tt()
def _functions(tt, terms):
    funs = [tt] * terms if callable(tt) else list(tt.values()) if isinstance(tt, dict) else list(tt)
    if len(funs) != terms or not all(callable(g) for g in funs):
        raise InvalidTypeError("tt must be a function of time, or a list with one function per tt() term")
    return funs


def _one_argument(g):
    try:
        p = inspect.signature(g).parameters.values()
    except (TypeError, ValueError):                      # a function without a readable signature, such as numpy.log
        return
    if sum(q.default is q.empty and q.kind not in (q.VAR_POSITIONAL, q.VAR_KEYWORD) for q in p) > 1:
        raise InvalidTypeError("tt must be a function of the time only, function(t): the term tt(x) is x multiplied by tt(time)")


def _values(g, times, j):
    """The function number j of the user at the times, which it receives as one array."""
    try:
        v = np.asarray(g(times.copy()), dtype=np.float64)
    except (TypeError, ValueError) as e:
        raise InvalidTypeError(f"tt function {j + 1} failed: {e} (it receives all times as one numpy array: use numpy.log, not math.log)") from e
    if v.shape != times.shape or not np.isfinite(v).all():
        raise InvalidInputError(f"tt function {j + 1} must return a finite value for every time (log(t) needs t > 0)")
    return v


def _split(f, weights, tt, ties):
    """Every row cut at the event times inside its (entry, time] interval, the tt() columns multiplied by the function of time at the end of
    the piece: the partial likelihood of these rows is that of log h(t | x) = log h0(t) + beta x + gamma x g(t) (Therneau and Grambsch 2000,
    chapter 6). Returns the rows and the cluster of each."""
    n = len(f.time)
    entry = np.zeros(n) if f.entry is None else f.entry
    et, size = np.unique(f.time[f.status == 1]), np.empty(1)
    check(lib.sc_te_split_size(n, entry, f.time, len(et), et, size), "splitting of follow-up")
    if size[0] > MAX_SPLIT:
        raise InvalidInputError(f"tt(): splitting at every event time would create {size[0]:,.0f} rows; use fewer distinct times (round them) or split "
                                "follow-up into periods yourself")
    cap = int(size[0])
    idx, start, stop = np.empty(cap, dtype=np.int32), np.empty(cap), np.empty(cap)
    status, m = np.empty(cap, dtype=np.int32), np.zeros(1, dtype=np.int32)
    check(lib.sc_te_split(n, entry, f.time, f.status, len(et), et, cap, idx, start, stop, status, m), "splitting of follow-up")
    k = int(m[0])
    idx, start, stop, status = (v[:k].copy() for v in (idx, start, stop, status))
    X = f.X[idx]
    for j, (g, col) in enumerate(zip(_functions(tt, len(f.tt_cols)), f.tt_cols)):
        _one_argument(g)
        X[:, col] = _ew.ew(_ew.MUL, X[:, col], _values(g, stop, j))
    own = lambda v: None if v is None else v[idx]
    return Rows(stop, status, X, start, own(f.strata), own(weights), own(f.offset), ties), idx if f.cluster is None else _labels(f.cluster)[idx]


# ---------------------------------------------------------------------------------------------- the class
class CoxFit(SurvXFit):
    """The result of :func:`cox`. Attributes: ``coefficients``, ``vcov_matrix`` (robust when asked for; also ``vcov()``), ``vcov_model``, ``loglik``,
    ``loglik_null`` (without covariates), ``n`` (rows used), ``nevent``, ``iterations``, ``converged``, ``ties``, ``robust``, ``strata_levels``,
    ``cluster``, ``tt`` (the functions of time and their columns) and the data (``time``, ``status``, ``X``, ``entry``, ``weights``, ``offset``)."""
    _r_class = "CoxFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged",
              "flags", "time", "status", "X", "ties", "weights", "offset", "offset_terms", "loglik_null", "entry", "strata", "strata_levels",
              "strata_vars", "cluster", "robust", "vcov_model", "tt")

    simulate = simulator(step=True, competing=False)

    def _plain(self):
        return all(v is None for v in (self.entry, self.strata, self.tt, self.weights, self.offset))

    def _method_keys(self):
        return ["cox1972", "efron1977" if self.ties == "efron" else "breslow1974", "breslow1974", *design_keys(self), *(["harrell1982"] if self._plain() else [])]

    def _loglik_nobs(self):
        return self.nevent                                    # Volinsky and Raftery (2000), section 3

    def _rows(self):
        return Rows(self.time, self.status, self.X, self.entry, self.strata, self.weights, self.offset, self.ties)

    def _no_tt(self, what):
        if self.tt is not None:
            raise InvalidInputError(f"{what} is not available for a model with time-varying coefficients (tt()); use estimates(fit) and tt_effect(fit, times) "
                                    "for the effect at chosen times")

    def _anova_ok(self):
        if self.robust:
            warn("anova: the likelihood-ratio test ignores the clustering of the robust variance")

    def _report(self, level, detail):
        e, df = estimates(self, level=level), len(self.coefficients)
        (stat,), (p,) = _core.lr_test(self.loglik, self.loglik_null, df)
        out = [f"Cox proportional hazards regression ({self.ties} method for ties)",
               f"  {'Subjects' if self.entry is None else 'Rows'}: {self.n}   events: {self.nevent}   censored: {self.n - self.nevent}", *design_lines(self), "",
               *(["Effect of covariates: hazard ratio (HR)", *effect_lines(e, "HR", level, self.xlevels), ""] if df else [OFFSET_ONLY]), *self._tt_lines(level)]
        steady = np.array([not t.startswith("tt(") for t in e["term"]], dtype=bool)
        out += [*reading_lines(Table({k: e[k][steady] for k in e.names}), self.xlevels, "PH", "the event", level), "",
                f"Fit: log partial likelihood {self.loglik:.2f} | AIC {self.AIC():.2f} | {df} coefficients",
                *([f"     likelihood ratio test against no covariates: chi-square {stat:.2f} on {df} df, p {test_text(p)}"] if df else [])]
        if self._plain() and df:
            out += concordance_line(_core.linpred(self.X, self.coefficients.values), self.time, self.status)
        if detail:
            out += [f"     log partial likelihood without covariates: {self.loglik_null:.3f}; iterations: {self.iterations}"]
        if detail and df:
            out += ["", "HR > 1: the event occurs at a higher rate; HR < 1: at a lower rate.",
                    "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                    "Check proportional hazards with ph_test(fit); absolute risks with fit.predict(newdata, times, type=\"survival\")."]
        return [*out, *status_lines(self.converged, self.flags), "", *_render.method_lines(self._method_keys())]

    def _tt_lines(self, level):
        """What the tt() rows mean, and the hazard ratio at the quartiles of the event times."""
        if self.tt is None:
            return []
        te = tt_effect(self, level=level)
        percent = int(_ew.ew(_ew.ROUND, _ew.ew(_ew.MUL, level, 100)))
        rows = _render.table_lines({"covariate": te["term"], "time": fmt.format_real(_ew.ew(_ew.SIGNIF, te["time"], 4)), "HR": [f"{v:.3f}" for v in te["hr"]],
                                    f"{percent}% CI": [f"{a:.3f} to {b:.3f}" for a, b in zip(te["lower"], te["upper"])]})
        return ["Time-varying effects: tt(x) is the change of log HR of x per unit of g(t); HR of x at time t = exp(b_x + b_tt g(t)):", *rows,
                "(tt_effect(fit, times) for other times)", ""]

    @public(type=("lp", "survival"))
    def predict(self, newdata=None, times=None, type=None, cause=None):
        """The linear predictor, or survival probabilities at chosen times.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of strata() and offset(); None: the rows of the fit.
        times : array-like or None
            Times of the survival probabilities.
        type : {"lp", "survival"}
            None: "survival" when times are given, else "lp".

        Returns
        -------
        numpy.ndarray or NamedMatrix
            "lp": one value per row. "survival": one row per row of newdata and one column per time, exp(-H0(t) exp(lp)) with the Breslow
            baseline of the stratum of the row. The value is 1 before the first event time and constant after the last one.
        """
        single_cause(cause)
        self._no_tt("predict()")
        kind = type or ("lp" if times is None else "survival")
        if kind == "lp" and times is not None:
            raise InvalidInputError('predict() of a cox() fit: type = "lp", the linear predictor, does not depend on time; omit times, or use type = "survival"')
        X, _ = sx_new_x(self._frame, newdata)
        offset, beta = sx_new_offset(self._frame, newdata), self.coefficients.values
        if kind == "lp":
            return _core.linpred(X, beta, offset)
        if times is None:
            raise InvalidInputError('times are needed for type = "survival"')
        times = np.atleast_1d(np.asarray(times, dtype=np.float64))
        rows = self._rows()
        rows.X, X = _core.centred(rows.X, beta, X)
        H = step_by_stratum(rows.baseline(beta), times, sx_new_strata(self._frame, newdata))
        return NamedMatrix(_core.ph_predict(X, beta, H, offset), None, time_columns(times))

    @public(type=RESIDUALS)
    def residuals(self, type="martingale", cause=None):
        """Residuals of the fit.

        type: "martingale", "deviance" or "coxsnell" (one value per row); "schoenfeld" or "scaledsch" (one row per event, in the order of time
        within strata, the times in ``attrs["time"]``); "dfbeta" or "dfbetas" (the influence of every row on the coefficients, "dfbetas" in
        units of their standard errors).
        """
        single_cause(cause)
        self._no_tt("residuals()")
        return self._rows().residuals(self.coefficients.values, self.vcov_model.values, type, self.coefficients.names)

    @figure(omit=("interval", "reference", "shade"))
    def plot(self, d, newdata=None, times=None, percent=False, grid=False, labels=None):
        """Predicted survival curves, one per row of ``newdata``; without it the average of the curves of the rows of the fit.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, one curve per row.
        times : array-like or None
            Times at which the curves are computed; None: every event time.
        percent : bool
            Probabilities as percentages.
        grid : bool
            Light horizontal lines.
        labels : list of str or None
            Names of the curves in the legend.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker : one value or one for every curve
            Colour, line type, line width and marker.
        ax, figsize, style
            Axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        self._no_tt("plot()")
        if times is None:
            times = np.r_[0.0, self.time[self.status == 1], _core.reduce(_core.MAX, self.time)]
        times = np.unique(np.asarray(times, dtype=np.float64))
        P = self.predict(newdata, times, "survival").values
        if newdata is None:
            P, names = _core.col_means(P).reshape(1, -1), ["average"]
        else:
            complete_rows(len(P), P)
            index = getattr(newdata, "index", None)
            plain = index is None or callable(index) or type(index).__name__ == "RangeIndex" or len(set(map(str, index))) < len(P)
            names = [f"profile {i + 1}" for i in range(len(P))] if plain else [str(v) for v in index]
        names = group_names(labels, names)
        d.texts(xlab="Time", ylab="Survival probability", subtitle="Cox model: " + (
            "survival averaged over the subjects of the sample" if newdata is None else "predicted survival at the given covariate values") + " (Breslow baseline)")
        d.series(names)
        ax, = d.panels()
        axes_of_time(d, ax, times[-1], 1.02, percent, grid)
        for i, s in enumerate(P):
            d.step(ax, i, times, s)
        return Table({"curve": np.repeat(np.array(names, dtype=object), len(times)), "time": np.tile(times, len(P)), "surv": P.reshape(-1)})


# ---------------------------------------------------------------------------------------------- the functions
@public(ties=("efron", "breslow"))
def cox(formula, data, ties="efron", weights=None, robust=False, max_iter=50, tol=1e-10, tt=None):
    """Cox proportional hazards regression.

    The effect of covariates on the hazard (the instantaneous rate of the event) without an assumption about the shape of the baseline hazard.
    Ties, strata, delayed entry, time-varying covariates, case weights, correlated rows (robust variance), time-varying coefficients and a shared
    gamma frailty are supported.

    Use it when there is one type of event and the question is how covariates change the rate at which it happens. With competing events the
    probability of an event needs other models.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"``; the status is 0 (censored) or 1 (event). ``"Event(time, status, entry) ~ ..."`` for delayed entry, or for
        (start, stop] rows of covariates that change over the follow-up. Special terms on the right: ``strata(v1, v2)`` (a baseline hazard for every
        combination), ``cluster(id)`` (correlated rows, robust variance), ``offset(v)`` (a known term of the linear predictor; alone, ``~ offset(v)``, only the baseline is estimated), ``tt(x)`` (a
        time-varying coefficient, with the argument tt) and ``frailty(id)`` (a shared gamma frailty; the result is then a FrailtyFit).
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    ties : {"efron", "breslow"}
        How tied event times are handled. Efron's method is more accurate with many ties; without ties both are the same.
    weights : array-like or None
        Non-negative case weights, one per row of data. With sampling or inverse-probability weights also set ``robust=True``.
    robust : bool
        The robust (sandwich) variance of Lin and Wei (1989). It is used without asking when the formula has cluster().
    max_iter : int
        Largest number of Newton-Raphson iterations.
    tol : float
        Iteration stops when the relative change of the log partial likelihood is below tol.
    tt : callable, list of callables or None
        The function of time g(t) of the tt() terms, for example ``numpy.log`` or ``lambda t: t > 2``; it receives the times as one array. A list
        gives one function per tt() term.

    Returns
    -------
    CoxFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``logLik()``, ``AIC()``, ``BIC()``, ``predict(newdata, times, type)``,
        ``residuals(type)``, ``plot(newdata)``, ``anova(larger)``, ``update("~ . - x")`` and ``to_frame()``. With frailty(): a FrailtyFit.

    Notes
    -----
    The coefficients maximise the partial likelihood of Cox (1972) with the ties of Efron (1977) or Breslow (1974). With strata() it is the product
    over the strata. With an entry time a row is at risk at t when entry < t <= time (Andersen and Gill 1982). The baseline hazard is the Breslow
    estimator for a subject with all covariates 0; numeric covariates are not centred. With tt() the model is
    h(t | x) = h0(t) exp(beta x + gamma x g(t)); every row is split at the event times, so many distinct event times make large data. Predictions and
    residuals are not defined for such models: use :func:`tt_effect`. Collinear covariates stop the fit with their names.
    Sources: ``sx_references("cox")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> x, arm = r.normal(size=300), np.repeat(["A", "B"], 150)
    >>> event, censored = r.exponential(np.exp(-0.7 * x)), r.exponential(2, 300)
    >>> data = {"time": np.minimum(event, censored), "status": (event <= censored).astype(int), "x": x, "arm": arm}
    >>> fit = survx.cox("Event(time, status) ~ x + arm", data)
    >>> fit.coef().names
    ['x', 'armB']
    >>> fit.predict({"x": [0, 1], "arm": ["A", "B"]}, times=[0.5, 1]).shape
    (2, 2)
    """
    max_iter, given = int(max_iter), weights
    f = sx_frame(formula, data, entry_ok=True, what="cox()", specials_ok=True, tt_ok=True, frailty_ok=True, offset_ok=True)
    if (f.status > 1).any():
        raise InvalidInputError("cox() needs a 0/1 status; use csc() for cause-specific Cox models")
    args = {"ties": ties, "weights": given, "robust": bool(robust), "max_iter": max_iter, "tol": float(tol), "tt": tt}
    defaults = {"ties": "efron", "weights": None, "robust": False, "max_iter": 50, "tol": 1e-10, "tt": None}
    record = Record("cox", {"formula": formula, **args, "robust": bool(robust) or f.cluster is not None}, removed=len(f.mf.omitted))
    common = dict(settings=record, _record=record, model_call=_call_text("cox", formula, args, defaults), _data=data, _call=(cox, formula, args),
                  _frame=light_frame(f), terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, time=f.time, status=f.status, X=f.X, offset=f.offset,
                  offset_terms=f.offset_terms, strata=f.strata, strata_levels=f.strata_levels, strata_vars=f.strata_vars)
    if f.frailty is not None:
        from .frailty import cox_frailty
        if weights is not None:
            raise InvalidInputError("frailty() cannot be combined with weights")
        if robust:
            raise InvalidInputError("frailty() models the dependence within clusters; robust = TRUE is not needed")
        return cox_frailty(f, common, max(max_iter, 100), tol)
    n, names = len(f.time), f.colnames
    if not names and f.offset is None:
        raise InvalidInputError("at least one covariate or an offset() is needed")
    if weights is not None:
        weights = numeric_vector(weights, "weights", allow_bool=True)
        if len(weights) != n + len(f.mf.omitted):
            raise InvalidInputError("weights must have one value per row of data")
        weights = np.delete(weights, f.mf.omitted)
        if not (np.isfinite(weights) & (weights >= 0)).all():
            raise InvalidInputError("weights must be finite and not negative")
        if not (weights > 0).any():
            raise InvalidInputError("all weights are zero")
    robust = bool(robust) or f.cluster is not None
    cluster = None if f.cluster is None else _labels(f.cluster)
    if len(f.tt_cols):
        if tt is None:
            raise InvalidInputError("the formula has tt() terms: give the function of time, for example tt=numpy.log")
        rows, own = _split(f, weights, tt, ties)
    else:
        rows, own = Rows(f.time, f.status, f.X, f.entry, f.strata, weights, f.offset, ties), cluster
    beta, V, info = rows.fit(max_iter, tol)
    return CoxFit(**common, coefficients=NamedVector(beta, names), vcov=NamedMatrix(rows.robust(beta, V, own) if robust else V, names),
                  vcov_model=NamedMatrix(V, names), loglik=info.loglik, loglik_null=info.loglik_init, n=n, nevent=info.n_events, iterations=info.iterations,
                  converged=bool(info.converged), flags=info.flags, ties=ties, weights=weights, entry=f.entry, cluster=cluster, robust=robust,
                  tt={"fun": tt, "cols": f.tt_cols} if len(f.tt_cols) else None)


@public()
def tt_effect(fit, times=None, level=0.95):
    """Hazard ratio at chosen times for time-varying coefficients.

    For a Cox model with tt() terms, the hazard ratio exp(beta + gamma g(t)) of every such covariate at the requested times, with a Wald interval.
    It turns the two coefficients of a time-varying effect into the quantity to report.

    Parameters
    ----------
    fit : CoxFit
        A model fitted by :func:`cox` with tt() terms.
    times : array-like or None
        Positive times; None: the quartiles of the event times.
    level : float
        Confidence level.

    Returns
    -------
    Table
        term, time, g (the function of time), log_hr, se, hr, lower and upper.

    Notes
    -----
    The variance is V(beta, beta) + g(t)^2 V(gamma, gamma) + 2 g(t) V(beta, gamma); without the covariate itself in the model beta is 0. The limits
    hold for one time. Times outside the range of the event times extrapolate the chosen function. Sources: ``sx_references("tt_effect")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(4)
    >>> x = r.integers(0, 2, 300)
    >>> event, censored = 3 * r.weibull(np.where(x == 1, 0.7, 1.5)), r.uniform(0, 6, 300)
    >>> data = {"time": np.minimum(event, censored), "status": (event <= censored).astype(int), "x": x}
    >>> fit = survx.cox("Event(time, status) ~ x + tt(x)", data, tt=np.log)
    >>> effect = survx.tt_effect(fit, times=[0.5, 1, 2, 4])
    >>> effect["term"].tolist()
    ['x', 'x', 'x', 'x']
    """
    if not isinstance(fit, CoxFit) or fit.tt is None:
        raise InvalidTypeError("fit must be a cox() model with tt() terms")
    t = _core.quantile(fit.time[fit.status == 1], [0.25, 0.5, 0.75], 1) if times is None else np.atleast_1d(np.asarray(times, dtype=np.float64))
    if not (np.isfinite(t) & (t > 0)).all():
        raise InvalidInputError("times must be positive, finite numbers: the functions of time in tt() are evaluated at event times, which are above zero")
    b, V, zq, names, nt = fit.coefficients, fit.vcov_matrix.values, upper_quantile(level), fit.coefficients.names, len(t)
    parts = []
    for j, (g, col) in enumerate(zip(_functions(fit.tt["fun"], len(fit.tt["cols"])), fit.tt["cols"])):
        term, value = names[col][3:-1], _values(g, t, j)
        ix = np.array([names.index(term) if term in names else -1, col], dtype=np.int32)
        est, se, hr, lower, upper, p = (np.empty(nt) for _ in range(6))
        check(lib.sc_te_effect(nt, 1, value, len(b), b.values, np.ascontiguousarray(V).reshape(-1), ix, zq, est, se, hr, lower, upper, p), "tt() effect")
        parts.append({"term": np.full(nt, term, dtype=object), "time": t, "g": value, "log_hr": est, "se": se, "hr": hr, "lower": lower, "upper": upper})
    return Table({k: np.concatenate([q[k] for q in parts]) for k in parts[0]})
