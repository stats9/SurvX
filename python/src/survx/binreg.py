"""cifreg_binom(): port of r/R/zzb-binreg.R, direct binomial regression of the cumulative incidence at one time."""
import ctypes

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import _finite, _numbers, public
from ._errors import InvalidInputError, NoEventsError, check
from ._formula import sx_frame, sx_new_offset, sx_new_x
from ._lib import lib
from ._marshal import FitInfo
from ._models import SurvXFit, codes_of, effect_lines, own_cause, pretty_terms, status_lines
from ._plot._curves import percent_text
from ._plot._figure import figure
from ._plot._forest import draw_forest
from ._render import method_lines
from ._result import UndefinedMethodError, _no
from ._settings import Record
from .cox import _labels, light_frame
from .finegray import _case_weights, _censoring_groups, _model_covariates
from .methods import est_frame, estimates
from .nonparametric import _call_text
from .results import NamedMatrix, NamedVector

LINKS = ("logit", "cloglog")
NO_LIKELIHOOD = ("logLik", "AIC", "BIC")


def _design(X):
    """The design matrix with the column of the intercept (the model of one time needs a level)."""
    return np.column_stack([np.ones(len(X)), X])


def _fit(time, status, X, cause, tau, link, weights, offset, group, cens_z, cluster, max_iter=50, tol=1e-10, influence=False):
    """The fit of the core (ADR-014)."""
    n, p = X.shape
    pc = 0 if cens_z is None else cens_z.shape[1]
    code, nc = (None, 0) if cluster is None else codes_of(cluster)
    beta, robust, exact, ipcw, info = np.zeros(p), np.zeros(p * p), np.zeros(p * p), np.zeros(n), FitInfo()
    infl, cb, cv = np.zeros((nc or n) * p) if influence else None, np.zeros(max(pc, 1)), np.zeros(max(pc, 1) ** 2)
    rc = lib.sc_binreg_fit(n, p, time, status, cause, tau, LINKS.index(link), np.ascontiguousarray(X), weights, offset, group, pc,
                           None if cens_z is None else np.ascontiguousarray(cens_z), code, nc, max_iter, tol, beta, robust, exact, infl, cb, cv, ipcw,
                           ctypes.byref(info))
    if rc == -3:
        raise NoEventsError(f"cifreg_binom: no event of cause {cause} up to time {fmt.format_real([tau])[0]}")
    check(rc, "cifreg_binom")
    return dict(beta=beta, robust=robust.reshape(p, p), exact=exact.reshape(p, p), influence=None if infl is None else infl.reshape(-1, p),
                cens=(cb, cv.reshape(pc, pc)) if pc else None, ipcw=ipcw, info=info)


class BinRegFit(SurvXFit):
    """The result of :func:`cifreg_binom`. Attributes: ``coefficients``, ``vcov_matrix`` (as chosen by variance; also ``vcov()``), ``vcov_robust``,
    ``vcov_analytic``, ``cause``, ``horizon`` (the time), ``link``, ``n``, ``nevent``, ``converged``, ``ipcw`` (the weights 1/G, 0 for subjects censored
    before the time), ``cens_coefficients`` and ``cens_vcov`` (of the model for censoring) and the data."""
    _r_class = "BinRegFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged",
              "flags", "time", "status", "X", "cause", "horizon", "link", "variance", "vcov_robust", "vcov_analytic", "weights", "offset", "offset_terms",
              "cluster", "cens_group", "cens_levels", "cens_text", "cens_z", "cens_formula", "cens_coefficients", "cens_vcov", "ipcw")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return ("simulate() is not defined for a binomial regression of the incidence: it models the risk at stated times, not the event times; "
                    "use csc() or directcif()")
        if generic in NO_LIKELIHOOD:
            return ("cifreg_binom() solves an estimating equation with estimated weights; it has no likelihood, so logLik(), AIC() and BIC() are not defined")
        return super()._undefined_text(generic)

    def _method_keys(self):
        return ["scheike_zhang_gerds2008", "scheike_zhang2011", "breslow1974", "lin_wei1989", *(["cox1972"] if self.cens_z is not None else []), "white1982"]

    def _cause(self, cause):
        own_cause(self.cause, cause)

    # an estimating equation has no likelihood: these stop with a message
    logLik, AIC, BIC = (_no(k, k) for k in NO_LIKELIHOOD)

    def _anova_ok(self):
        raise UndefinedMethodError(self._undefined_text("logLik"))

    def model_matrix(self):
        """The design matrix with the intercept, one row per row used."""
        return NamedMatrix(self.X, None, self.coefficients.names)

    def _estimates(self, level):
        names = self.coefficients.names
        return est_frame(self.cause, names, "beta", "log odds ratio of the cumulative incidence" if self.link == "logit" else
                         "complementary log-log coefficient of the cumulative incidence", self.coefficients.values, _core.se_of(self.vcov_matrix.values), level,
                         [k != "(Intercept)" for k in names])

    # ---- the report
    def _report(self, level, detail):
        e, logit = estimates(self, level=level), self.link == "logit"
        none = all(t == "(Intercept)" for t in e["term"])
        three = lambda v: fmt.format_real([v], 3)[0]
        out = [f"Direct binomial regression for the cumulative incidence of cause {self.cause} at time {fmt.format_real([self.horizon])[0]} "
               f"({'logit' if logit else 'complementary log-log'} link)",
               f"  Subjects: {self.n}   events of cause {self.cause} by this time: {self.nevent}   censored before this time: "
               f"{np.count_nonzero((self.status == 0) & (self.time < self.horizon))}"]
        if self.weights is not None:
            out.append("  Case weights: used in the estimating equation and in the censoring model")
        if self.cens_text is not None:
            out.append(f"  Censoring groups: {self.cens_text} ({len(self.cens_levels)} levels)")
        if self.cens_z is not None:
            b = self.cens_coefficients
            out.append(f"  Censoring model: Cox regression on {self.cens_formula} (Breslow baseline; coefficients "
                       + ", ".join(f"{k} = {v}" for k, v in zip(b.names, fmt.format_real(b.values, 3))) + ")")
        else:
            out.append("  Censoring model: no covariates (Breslow estimate of the censoring distribution)")
        if self.offset is not None:
            out.append("  Offset: " + " + ".join(self.offset_terms))
        w = self.ipcw[self.ipcw > 0]
        over = "subjects" if self.cluster is None else "clusters"
        out += [f"  Weights 1/G: median {three(_core.quantile(w, [0.5])[0])}, maximum {three(_core.reduce(_core.MAX, w))}",
                "  Standard errors: " + (f"analytic over {over} (infinitesimal jackknife; includes the estimated censoring model)" if self.variance == "analytic"
                                         else f"robust sandwich over {over}, censoring weights taken as known"), "",
                *(["No covariates: the estimates are given by estimates(fit) and predict(fit)."] if none else
                  ["Effect of covariates: odds ratio (OR) of the cumulative incidence at this time" if logit else "Effect of covariates: exp(coefficient), complementary log-log link",
                   *effect_lines(e, "OR" if logit else "exp(b)", level, self.xlevels)])]
        if detail and not none:
            out += ["", "The model describes one time; the coefficients at another time can differ (use one fit per time).",
                    "Numeric covariates: effect of a one-unit increase; categorical covariates: level against the reference level.",
                    "Absolute risks for a patient: predict(fit, newdata)."]
        return [*out, *status_lines(self.converged, self.flags), "", *method_lines(self._method_keys())]

    # ---- predictions
    @public(type=("risk", "lp"))
    def predict(self, newdata=None, type="risk", times=None, cause=None):
        """The cumulative incidence of the cause at the time of the model.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of offset(); None: the rows of the fit.
        type : {"risk", "lp"}
            The risk, or the linear predictor.
        times : float or None
            Only the time of the fit is accepted: the model says nothing about other times.
        cause : int or None
            Only the cause of the fit is accepted.

        Returns
        -------
        numpy.ndarray
            One value per row; missing where a covariate is missing.
        """
        self._cause(cause)
        if times is not None and (np.atleast_1d(np.asarray(times, dtype=np.float64)) != self.horizon).any():
            raise InvalidInputError(f"the model was fitted for the cumulative incidence at time {fmt.format_real([self.horizon])[0]} only; fit it at the time you need")
        X = self.X if newdata is None else _design(sx_new_x(self._frame, newdata)[0])
        eta = _core.linpred(X, self.coefficients.values, self.offset if newdata is None else sx_new_offset(self._frame, newdata))
        if type == "lp":
            return eta
        return _ew.ew(_ew.PLOGIS, eta) if self.link == "logit" else _ew.ew(_ew.COMPLEMENT, _ew.ew(_ew.EXP_NEG, _ew.ew(_ew.EXP, eta)))

    @public(type=("dfbeta", "dfbetas"))
    def residuals(self, type="dfbeta", cause=None):
        """The influence of every subject (every cluster with cluster()) on the coefficients, the estimation of the censoring distribution included.

        type: "dfbeta", or "dfbetas" in units of the standard errors.
        """
        self._cause(cause)
        r = _fit(self.time, self.status, self.X, self.cause, self.horizon, self.link, self.weights, self.offset, self.cens_group, self.cens_z, self.cluster,
                 influence=True)
        D = r["influence"]
        if type == "dfbetas":
            D = _ew.ew(_ew.DIV, D.reshape(-1), np.tile(_core.se_of(r["exact"]), len(D))).reshape(D.shape)
        names = None if self.cluster is None else [fmt.as_character_num(v) if isinstance(v, (float, np.floating)) else str(v) for v in dict.fromkeys(self.cluster.tolist())]
        return NamedMatrix(D, names, self.coefficients.names)

    @figure(omit=("shade", "legend", "alpha", "yscale"))
    def plot(self, d, level=0.95, cause=None):
        """The effects of the covariates as a forest plot: odds ratios (logit link) or exp(coefficient), with Wald intervals, on a logarithmic axis.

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
        keep = e["term"] != "(Intercept)"
        if not keep.any():
            raise InvalidInputError("the model has no covariate effect to plot")
        d.texts(subtitle=f"Cause {self.cause}, time {fmt.format_real([self.horizon])[0]}: effects with {percent_text(level)} intervals",
                xlab="Odds ratio of the cumulative incidence (log scale)" if self.link == "logit" else "exp(coefficient) (log scale)")
        if d.o["xscale"] == "linear":
            d.texts(xlab="Odds ratio of the cumulative incidence" if self.link == "logit" else "exp(coefficient)")
        return draw_forest(d, pretty_terms(e["term"][keep], self.xlevels), *(e[k][keep] for k in ("exp_estimate", "exp_lower", "exp_upper")), 1.0, True)


# ---------------------------------------------------------------------------------------------- the function
@public(link=LINKS, variance=("analytic", "robust"))
def cifreg_binom(formula, data, time, cause=1, link="logit", censoring=None, censoring_strata=None, weights=None, variance="analytic", max_iter=50, tol=1e-10):
    """Direct binomial regression for the cumulative incidence at a fixed time.

    Models the cumulative incidence of one cause at a single time directly, P(T <= time, cause | x) = mu(x'b), with a logit or a complementary
    log-log link. Subjects whose status at the time is known are weighted by the inverse probability of being uncensored (Scheike, Zhang and Gerds
    2008), estimated without covariates, within groups, or from a Cox model for the censoring time.

    Use it when the effect of covariates on the absolute risk at one time is wanted without proportional hazards over time, for example the odds
    ratio of a relapse within 5 years. For the whole follow-up use :func:`fg` or :func:`directcif`. One fit describes one time.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ x + g"``; the status is 0 (censored) or the number of the event type. Special terms on the right: ``cluster(id)``
        (correlated rows) and ``offset(v)``. ``strata()`` and delayed entry are not available.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing value in a variable of the formula are removed.
    time : float
        The time, one positive number, at which the cumulative incidence is modelled.
    cause : int
        The event type of interest; all other non-zero codes are competing events.
    link : {"logit", "cloglog"}
        "logit": the effects are odds ratios. "cloglog": complementary log-log.
    censoring : str or None
        ``"~ age + sex"``: covariates of a Cox model for the censoring time. None: censoring does not depend on covariates.
    censoring_strata : str or None
        ``"~ site"``: groups with their own baseline hazard of censoring.
    weights : array-like or None
        Non-negative case weights, one per row of data; zero leaves the row out.
    variance : {"analytic", "robust"}
        "analytic": the infinitesimal jackknife, which includes the estimation of the censoring model. "robust": the sandwich with the weights of the
        censoring taken as known.
    max_iter : int
        Largest number of iterations of Newton's method.
    tol : float
        Relative convergence tolerance.

    Returns
    -------
    BinRegFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``predict(newdata, type)``, ``residuals(type)``, ``plot()`` (forest plot),
        ``update("~ . - x")`` and ``to_frame()``. ``logLik()``, ``AIC()``, ``BIC()`` and ``anova()`` stop: an estimating equation has no likelihood.

    Notes
    -----
    The equation is that of type I of ``mets::binreg``: sum_i w_i g(eta_i) (Y_i K_i / G_i - mu_i) x_i = 0, with Y_i = 1 for an event of the cause by the
    time, K_i = 0 for subjects censored before it, and g = 1 for the logit link. The weights 1/G multiply the response only, so that every subject
    contributes; they are in ``ipcw``, and large ones mean that few subjects are still observed near the time. The model has an intercept. An odds ratio
    is close to a risk ratio only when the risk is small; report ``predict()`` next to it. With the complementary log-log link exp(b) equals a
    subdistribution hazard ratio when that ratio is constant up to the time. The complementary log-log link, case weights, groups, offsets and clusters
    are extensions of the published method. Collinear covariates stop the fit with their names. Sources: ``sx_references("cifreg_binom")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> x = r.normal(size=400)
    >>> relapse, death, end = r.exponential(5 * np.exp(-0.5 * x)), r.exponential(10, 400), r.exponential(7, 400)
    >>> time = np.minimum(np.minimum(relapse, death), end)
    >>> data = {"time": time, "status": np.where(time == end, 0, np.where(relapse < death, 1, 2)), "x": x}
    >>> fit = survx.cifreg_binom("Event(time, status) ~ x", data, time=3)
    >>> fit.coef().names
    ['(Intercept)', 'x']
    >>> fit.predict({"x": [-1, 1]}).shape
    (2,)
    """
    given = {"time": time, "cause": int(cause), "link": link, "censoring": censoring, "censoring_strata": censoring_strata, "weights": weights,
             "variance": variance, "max_iter": int(max_iter), "tol": float(tol)}
    defaults = {"time": None, "cause": 1, "link": "logit", "censoring": None, "censoring_strata": None, "weights": None, "variance": "analytic", "max_iter": 50, "tol": 1e-10}
    t = _numbers(time)
    if not (_finite(t) and len(t) == 1 and t[0] > 0 and np.ndim(time) == 0):
        raise InvalidInputError("time must be a single positive number: the time at which the cumulative incidence is modelled")
    if max_iter < 1:
        raise InvalidInputError("max_iter must be a whole number, 1 or larger")
    time, cause = t[0], int(cause)
    f = sx_frame(formula, data, entry_ok=False, what="cifreg_binom()", specials_ok=True, offset_ok=True)
    if f.strata is not None:
        raise InvalidInputError("strata() is not available in cifreg_binom(); use censoring_strata = ~ ... for groups with their own censoring distribution")
    X, names = _design(f.X), ["(Intercept)", *f.colnames]
    w = _case_weights(weights, f)
    group, levels, text = _censoring_groups(censoring_strata, data, f)
    cz = _model_covariates(censoring, data, f, "censoring")
    cluster = None if f.cluster is None else _labels(f.cluster)
    r = _fit(f.time, f.status, X, cause, time, link, w, f.offset, group, cz and cz[0], cluster, int(max_iter), float(tol))
    robust, exact, info = NamedMatrix(r["robust"], names), NamedMatrix(r["exact"], names), r["info"]
    record = Record("cifreg_binom", {"formula": formula, **given}, removed=len(f.mf.omitted))
    return BinRegFit(settings=record, _record=record, model_call=_call_text("cifreg_binom", formula, given, defaults), _data=data, _call=(cifreg_binom, formula, given),
                     _frame=light_frame(f), terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, coefficients=NamedVector(r["beta"], names),
                     vcov=exact if variance == "analytic" else robust, loglik=np.nan, n=len(f.time), nevent=info.n_events, iterations=info.iterations,
                     converged=bool(info.converged), flags=info.flags, time=f.time, status=f.status, X=X, cause=cause, horizon=time, link=link, variance=variance,
                     vcov_robust=robust, vcov_analytic=exact, weights=w, offset=f.offset, offset_terms=f.offset_terms, cluster=cluster, cens_group=group,
                     cens_levels=levels, cens_text=text, cens_z=cz and cz[0], cens_formula=cz and cz[2], cens_coefficients=cz and NamedVector(r["cens"][0], cz[1]),
                     cens_vcov=cz and NamedMatrix(r["cens"][1], cz[1]), ipcw=r["ipcw"])
