"""pseudo_glm(): port of r/R/zzc-pseudo.R, regression on jackknife pseudo-observations."""
import ctypes

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _finite, _numbers, public
from ._errors import InvalidInputError, NoEventsError, SurvXError, check
from ._formula import sx_frame, sx_new_offset, sx_new_x
from ._lib import lib
from ._marshal import FitInfo
from ._models import SurvXFit, codes_of, effect_lines, own_cause, pretty_terms, status_lines
from ._plot._curves import percent_text
from ._plot._figure import figure
from ._plot._forest import draw_forest
from ._result import UndefinedMethodError, _no
from ._settings import Record
from .cox import _labels, light_frame
from .finegray import _case_weights
from .methods import est_frame, estimates
from .nonparametric import _call_text
from .results import NamedMatrix, NamedVector, Table

TYPES = ("cuminc", "survival", "rmst", "rmtl")
LINKS = ("identity", "log", "cloglog", "logit")
MEASURES = {"cuminc": "cumulative incidence", "survival": "survival probability", "rmst": "restricted mean survival time", "rmtl": "restricted mean time lost"}
SCALES = {"identity": "difference in the ", "log": "log ratio of the ", "cloglog": "complementary log-log coefficient of the ", "logit": "log odds ratio of the "}
LABELS = {"identity": "difference", "log": "ratio", "cloglog": "exp(b)", "logit": "OR"}
NO_LIKELIHOOD = ("logLik", "AIC", "BIC")


def pseudo_observations(time, status, K, cause, type, times):
    """The exact jackknife pseudo-observations, one row per subject and one column per time, and the estimates of the whole sample."""
    n, nt = len(time), len(times)
    theta, est = np.empty(n * nt), np.empty(nt)
    check(lib.sc_pseudo_obs(n, time, status, K, cause, TYPES.index(type), nt, times, theta, est), "pseudo_glm")
    return theta.reshape(n, nt), est


def _rows(X, times, at):
    """The stacked design: for every row of X one row per time, with one indicator column per time of the fit; at: positions of the times."""
    D = np.zeros((len(X) * len(at), times))
    D[np.arange(len(D)), np.tile(at, len(X))] = 1
    return np.ascontiguousarray(np.column_stack([D, np.repeat(X, len(at), axis=0)]))


def _gee(y, X, link, weights, offset, cluster, n_cluster, max_iter, tol):
    N, p = X.shape
    beta, robust, model, info = np.zeros(p), np.zeros(p * p), np.zeros(p * p), FitInfo()
    rc = lib.sc_pseudo_gee(N, p, y, X, LINKS.index(link), weights, offset, cluster, n_cluster, max_iter, tol, beta, robust, model, ctypes.byref(info))
    if rc == -4:
        raise SurvXError("pseudo_glm(): no valid fit was reached (singular design, or the fitted mean left the range of the link); try another link")
    check(rc, "pseudo_glm")
    return beta, robust.reshape(p, p), model.reshape(p, p), info


def _corrected(time, status, K, cause, type, times, X, beta, link, weights, offset, cluster, n_cluster):
    p = len(beta)
    V = np.zeros(p * p)
    rc = lib.sc_pseudo_var_corrected(len(time), time, status, K, cause, TYPES.index(type), len(times), times, p, X, beta, LINKS.index(link), weights, offset,
                                     cluster, n_cluster, V)
    if rc == -4:
        raise SurvXError("pseudo_glm(): the corrected variance could not be computed (singular design)")
    check(rc, "pseudo_glm")
    return V.reshape(p, p)


def _effects(e):
    """The rows of the covariate effects of the table of estimates()."""
    own = e["role"] != "intercept"
    return Table({k: e[k][own] for k in e.names})


class PseudoGLMFit(SurvXFit):
    """The result of :func:`pseudo_glm`. Attributes: ``coefficients``, ``vcov_matrix`` (as chosen by variance; also ``vcov()``), ``vcov_robust``,
    ``vcov_corrected`` (or None), ``vcov_model``, ``theta`` (the pseudo-observations, one row per subject and one column per time), ``estimate`` (the
    estimates of the whole sample), ``type``, ``link``, ``times``, ``cause``, ``n``, ``nevent``, ``converged`` and the data."""
    _r_class = "PseudoGLMFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged",
              "flags", "time", "status", "X", "cause", "type", "link", "times", "variance", "vcov_robust", "vcov_corrected", "vcov_model", "theta",
              "estimate", "weights", "offset", "offset_terms", "cluster", "covariates")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for a pseudo-observation regression: it models a mean at stated times, not the event times; use cox(), "
                    "parsurv(), csc() or directcif()")
        if generic in NO_LIKELIHOOD:
            return "pseudo_glm() solves an estimating equation on pseudo-observations; it has no likelihood, so logLik(), AIC() and BIC() are not defined"
        if generic == "residuals":
            return "residuals() are not defined for pseudo_glm(); the pseudo-observations are in fit.theta"
        return super()._undefined_text(generic)

    def _method_keys(self):
        return ["andersen2003", "klein_andersen2005", "overgaard2017", "liang_zeger1986", "aalen_johansen1978"]

    def _cause(self, cause):
        own_cause(self.cause, cause)

    logLik, AIC, BIC, residuals = (_no(k, k) for k in (*NO_LIKELIHOOD, "residuals"))

    def _anova_ok(self):
        raise UndefinedMethodError(self._undefined_text("logLik"))

    def model_matrix(self):
        """The stacked design matrix: for every subject one row per time, with one intercept column per time."""
        return NamedMatrix(self.X, None, self.coefficients.names)

    @property
    def _scale(self):
        return SCALES[self.link] + MEASURES[self.type]

    def _estimates(self, level):
        names = self.coefficients.names
        intercept = [k == "(Intercept)" or k.startswith("time=") for k in names]
        return est_frame(self.cause, names, ["intercept" if k else "beta" for k in intercept], self._scale, self.coefficients.values,
                         _core.se_of(self.vcov_matrix.values), level, [not k and self.link != "identity" for k in intercept])

    # ---- the report
    def _report(self, level, detail):
        e, num = estimates(self, level=level), _render.num
        e = _effects(e)
        none = not len(e["term"])
        if none:
            tab = ["No covariates: the estimates are given by estimates(fit) and predict(fit)."]
        elif self.link == "identity":
            tab = _render.table_lines({"": pretty_terms(e["term"], self.xlevels), LABELS[self.link]: num(e["estimate"], 3),
                                       f"{_render.pct(level)} CI": [f"({a}, {b})" for a, b in zip(num(e["lower"], 3), num(e["upper"], 3))],
                                       "z": num(e["z"], 2), "p": _render.pval(e["p"])})
        else:
            tab = effect_lines(e, LABELS[self.link], level, self.xlevels)
        what = {"cuminc": f"cumulative incidence of cause {self.cause}", "rmtl": f"restricted mean time lost to cause {self.cause}"}.get(self.type, MEASURES[self.type])
        corrected = self.variance == "corrected"
        out = [f"Pseudo-observation regression of the {what} ({self.link} link)",
               f"  Subjects: {self.n}   events of cause {self.cause}: {self.nevent}   times: {', '.join(fmt.format_real(self.times, trim=True))}"]
        if self.weights is not None:
            out.append("  Case weights: used in the estimating equation")
        if self.offset is not None:
            out.append("  Offset: " + " + ".join(self.offset_terms))
        out += ["  Standard errors: " + ("corrected plug-in variance (Overgaard et al., 2017) over " if corrected else "robust sandwich over ")
                + ("subjects" if self.cluster is None else "clusters") + ("" if corrected else " (conservative for pseudo-observations)"),
                "", *([] if none else [f"Effect of covariates: {self._scale}"]), *tab]
        if detail and not none:
            out += ["", "One intercept per time; the covariate effects are common to all times.",
                    "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                    "Fitted values for a patient: predict(fit, newdata)."]
        return [*out, *status_lines(self.converged, self.flags), "", *_render.method_lines(self._method_keys())]

    # ---- predictions
    @public(type=("response", "lp"))
    def predict(self, newdata=None, times=None, type="response", cause=None):
        """The fitted measure at the times of the model.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of offset(); None: the rows of the fit.
        times : array-like or None
            Some of the times of the fit; None: all. The model says nothing about other times.
        type : {"response", "lp"}
            The measure (probability or mean time), or the linear predictor.
        cause : int or None
            Only the cause of the fit is accepted.

        Returns
        -------
        NamedMatrix
            One row per row of newdata and one column per time; missing where a covariate is missing.
        """
        self._cause(cause)
        tm = self.times if times is None else np.atleast_1d(np.asarray(times, dtype=np.float64))
        at = [np.flatnonzero(self.times == t) for t in tm]
        if any(len(k) == 0 for k in at):
            raise InvalidInputError("times must be among the times of the fit: " + ", ".join(fmt.format_real(self.times, trim=True)))
        X = self.covariates if newdata is None else sx_new_x(self._frame, newdata)[0]
        offset = self.offset if newdata is None else sx_new_offset(self._frame, newdata)
        k = len(tm)
        eta = _core.linpred(_rows(X, len(self.times), np.array([int(i[0]) for i in at])), self.coefficients.values, None if offset is None else np.repeat(offset, k))
        if type == "response":
            eta = {"identity": lambda e: e, "log": lambda e: _ew.ew(_ew.EXP, e), "logit": lambda e: _ew.ew(_ew.PLOGIS, e),
                   "cloglog": lambda e: _ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.EXP_NEG, _ew.ew(_ew.EXP, e)))}[self.link](eta)
        return NamedMatrix(eta.reshape(-1, k), None, fmt.format_real(tm, trim=True))

    @figure(omit=("shade", "legend", "alpha", "yscale"))
    def plot(self, d, level=0.95, cause=None):
        """The effects of the covariates as a forest plot: ratios on a logarithmic axis, differences (identity link) on a linear one, with Wald intervals.

        Parameters
        ----------
        level : float
            Level of the intervals.
        cause : int or None
            Only the cause of the fit is accepted.
        interval, reference : bool
            False leaves out the intervals, or the line of no effect.
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale
            Limits and ticks of the axes; ``xscale="linear"`` for a linear axis. The effects stand at the heights 1, 2, ... from below.
        col, lty, lwd, marker : one value or one for every effect
            Colour, line type and width of the intervals, and the symbol of the estimates.
        ax, figsize, style
            Axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``texts``, ``plot_data()`` and ``save(file)``. An effect without a finite estimate is not drawn.
        """
        self._cause(cause)
        e = estimates(self, level=level)
        e = _effects(e)
        if not len(e):
            raise InvalidInputError("the model has no covariate effect to plot")
        ratio = self.link != "identity"
        if not ratio and d.o["xscale"] == "log":
            raise InvalidInputError('xscale = "log" is not possible for differences (identity link), which can be negative')
        d.texts(subtitle=f"Pseudo-observation regression: effects with {percent_text(level)} intervals",
                xlab=self._scale + ("" if not ratio else " (exp)" if d.o["xscale"] == "linear" else " (exp, log scale)"))
        return draw_forest(d, pretty_terms(e["term"], self.xlevels), *(e[k] for k in (("exp_estimate", "exp_lower", "exp_upper") if ratio else
                                                                                       ("estimate", "lower", "upper"))), 1.0 if ratio else 0.0, ratio)


# ---------------------------------------------------------------------------------------------- the function
@public(type=TYPES, link=LINKS, variance=("robust", "corrected"))
def pseudo_glm(formula, data, times, cause=1, type="cuminc", link="identity", weights=None, variance="robust", max_iter=100, tol=1e-12):
    """Regression on jackknife pseudo-observations.

    A generalised linear model for the cumulative incidence, the survival probability, the restricted mean survival time or the restricted mean time lost
    at one or several fixed times (Andersen, Klein and Rosthoj 2003; Klein and Andersen 2005). The pseudo-observation of a subject is
    n theta - (n - 1) theta(-i), with theta the Aalen-Johansen (Kaplan-Meier) estimate and theta(-i) the estimate without subject i.

    Use it when an effect on an absolute measure at fixed times is wanted without proportional hazards, for example the risk difference of a 5-year relapse.
    The censoring must not depend on the covariates; otherwise use :func:`cifreg_binom` with ``censoring``. For the whole follow-up use :func:`fg` or
    :func:`csc`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"``; the status is 0 (censored) or the number of the event type. Special terms on the right: ``cluster(id)``
        (correlated rows) and ``offset(v)``. ``strata()`` and delayed entry are not available.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    times : float or array-like
        One or more positive times. The model has one intercept per time and common effects of the covariates.
    cause : int
        The cause of interest; for ``type="survival"`` and ``"rmst"`` every status above 0 is an event.
    type : {"cuminc", "survival", "rmst", "rmtl"}
        Cumulative incidence, survival probability, restricted mean survival time, or restricted mean time lost to the cause, up to each time.
    link : {"identity", "log", "cloglog", "logit"}
        The last two need a measure in (0, 1): "cuminc" or "survival".
    weights : array-like or None
        Non-negative case weights of the estimating equation, one per row of data. The pseudo-observations are computed without weights.
    variance : {"robust", "corrected"}
        "robust": the sandwich of Liang and Zeger (1986), scores summed over subjects or clusters. "corrected": the plug-in variance of Overgaard, Parner
        and Pedersen (2017) with the second-order term of the pseudo-observations; its time grows with the square of the number of subjects.
    max_iter : int
        Largest number of iterations.
    tol : float
        Relative convergence tolerance.

    Returns
    -------
    PseudoGLMFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``predict(newdata, times)``, ``plot()`` (forest plot), ``update("~ . - x")`` and
        ``to_frame()``. ``logLik()``, ``AIC()``, ``BIC()`` and ``residuals()`` stop with the reason; the pseudo-observations are in ``theta``.

    Notes
    -----
    A coefficient is a difference of the measure with the identity link (a risk difference, or a difference in mean time); its exponential is a ratio of
    risks or mean times with the log link, an odds ratio with the logit link, and with the complementary log-log link a ratio of -log(1 - F). With several
    times the effects are averages over the times. The leave-one-out estimates are exact. Several times, case weights, clusters and the restricted means are
    extensions of the published corrected variance. Collinear covariates stop the fit with their names. Sources: ``sx_references("pseudo_glm")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> x = r.normal(size=200)
    >>> relapse, death, end = r.exponential(5 * np.exp(-0.5 * x)), r.exponential(10, 200), r.exponential(10, 200)
    >>> time = np.minimum(np.minimum(relapse, death), end)
    >>> data = {"time": time, "status": np.where(time == end, 0, np.where(relapse < death, 1, 2)), "x": x}
    >>> fit = survx.pseudo_glm("Event(time, status) ~ x", data, times=[2, 4], link="cloglog")
    >>> fit.coef().names
    ['time=2', 'time=4', 'x']
    >>> fit.predict({"x": [-1, 1]}).shape
    (2, 2)
    """
    given = {"times": times, "cause": int(cause), "type": type, "link": link, "weights": weights, "variance": variance, "max_iter": int(max_iter), "tol": float(tol)}
    defaults = {"times": None, "cause": 1, "type": "cuminc", "link": "identity", "weights": None, "variance": "robust", "max_iter": 100, "tol": 1e-12}
    t = _numbers(times)
    if not (_finite(t) and all(k > 0 for k in t)):
        raise InvalidInputError("times must be one or more positive numbers: the times at which the measure is modelled")
    if max_iter < 1:
        raise InvalidInputError("max_iter must be a whole number, 1 or larger")
    times, cause = np.unique(np.array(t, dtype=np.float64)), int(cause)
    if link in ("cloglog", "logit") and type not in ("cuminc", "survival"):
        raise InvalidInputError(f'link = "{link}" needs a measure in (0, 1): use type = "cuminc" or "survival"')
    f = sx_frame(formula, data, entry_ok=False, what="pseudo_glm()", specials_ok=True, offset_ok=True)
    if f.strata is not None:
        raise InvalidInputError("strata() is not available in pseudo_glm()")
    n, nt = len(f.time), len(times)
    if n < 2:
        raise InvalidInputError("pseudo_glm() needs at least two subjects")
    w = _case_weights(weights, f)
    one = type in ("cuminc", "rmtl")
    if not (((f.status == cause) if one else (f.status > 0)) & (f.time <= times[-1])).any():
        raise NoEventsError(f"pseudo_glm: no event {f'of cause {cause} ' if one else ''}up to time {fmt.format_real(times[-1:])[0]}")
    K = max(1, int(f.status.max()), cause)
    theta, est = pseudo_observations(f.time, f.status, K, cause, type, times)
    cols = fmt.format_real(times, trim=True)
    X, names = _rows(f.X, nt, np.arange(nt)), [*(["(Intercept)"] if nt == 1 else [f"time={k}" for k in cols]), *f.colnames]
    cluster = None if f.cluster is None else _labels(f.cluster)
    code, nc = (np.arange(n, dtype=np.int32), n) if cluster is None else codes_of(cluster)
    each = lambda v: None if v is None else np.repeat(v, nt)
    beta, robust, model, info = _gee(np.ascontiguousarray(theta).reshape(-1), X, link, each(w), each(f.offset), each(code), nc, int(max_iter), float(tol))
    corrected = _corrected(f.time, f.status, K, cause, type, times, X, beta, link, each(w), each(f.offset), *((None, 0) if cluster is None else (code, nc))) if variance == "corrected" else None
    named = lambda V: None if V is None else NamedMatrix(V, names)
    record = Record("pseudo_glm", {"formula": formula, **given}, removed=len(f.mf.omitted))
    return PseudoGLMFit(settings=record, _record=record, model_call=_call_text("pseudo_glm", formula, given, defaults), _data=data, _call=(pseudo_glm, formula, given),
                        _frame=light_frame(f), terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, coefficients=NamedVector(beta, names),
                        vcov=named(robust if corrected is None else corrected), loglik=np.nan, n=n, nevent=int(np.count_nonzero(f.status == cause)), iterations=info.iterations,
                        converged=bool(info.converged), flags=info.flags, time=f.time, status=f.status, X=X, cause=cause, type=type, link=link, times=times,
                        variance=variance, vcov_robust=named(robust), vcov_corrected=named(corrected), vcov_model=named(model), theta=NamedMatrix(theta, None, cols),
                        estimate=NamedVector(est, cols), weights=w, offset=f.offset, offset_terms=f.offset_terms, cluster=cluster, covariates=f.X)
