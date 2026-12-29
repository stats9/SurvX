"""cure(): parametric models with a cured fraction, a port of r/R/cure.R."""
import ctypes
import math

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import public
from ._errors import InvalidInputError, SurvXError, check
from ._formula import (Frame, FormulaError, _absent, _kinds, check_collinear, delete_response, model_frame, model_matrix, parse_formula, refuse_offset, some_rows, sx_frame,
                       sx_new_x, terms_formula, x_levels)
from ._lib import lib
from ._marshal import FitInfo
from ._models import SurvXFit, codes_of, effect_lines, pretty_terms, ratio_text, reading_lines, single_cause, status_lines
from ._plot._curves import axes_of_time
from ._plot._figure import figure
from ._reval import Env
from ._rlang import deparse, symbols
from ._rvalues import as_column, column_names, row_na, take
from ._settings import Record
from ._sim_method import simulator
from ._validate import numeric_vector
from .cox import _labels, light_frame
from .methods import est_frame, estimates, upper_quantile
from .nonparametric import _call_text
from .parametric import Baseline, baseline_knots, case_weights, distribution, distribution_keys, effect_scale, natural_baseline
from .results import NamedMatrix, NamedVector, RList, Table

KINDS = ("mixture", "nonmixture")
TYPES = ("survival", "hazard", "uncured", "cured", "cumhaz")                         # the codes 0 to 4 of the core
RESIDUALS = ("martingale", "deviance", "coxsnell")


# ---------------------------------------------------------------------------------------------- the formula of the cured fraction
class _Rows:
    """The columns of the data with some of the rows."""

    def __init__(self, data, keep):
        self._data, self._keep = data, keep

    def keys(self):
        return column_names(self._data)

    def __getitem__(self, name):
        return take(as_column(str(name), self._data[name]), self._keep)


def _cure_terms(cure, data):
    """The terms of a formula given for the cured fraction."""
    node = parse_formula(cure)
    if len(node.args) != 1:
        raise FormulaError("cure must be a one-sided formula, e.g. ~ age")
    if "." in symbols(node):
        raise FormulaError("'.' is not available in the formula of the cured fraction: write the covariates, e.g. ~ age + stage")
    tt = terms_formula(node, specials=("strata", "cluster", "tt", "frailty"), data_names=Env(data).names)
    if any(tt.specials.values()):
        raise FormulaError("the formula of the cured fraction may contain ordinary covariates only: strata(), cluster(), tt() and frailty() are not allowed there "
                           "(cluster() belongs in the main formula)")
    refuse_offset(tt)
    return tt


def _complete(tt, data, weights):
    """The data and the weights without the rows that lack a covariate of the cured fraction, and the number of rows removed."""
    mf = model_frame(tt, data, na_action="pass")
    bad = np.zeros(mf.nrow, dtype=bool)
    for v in mf.columns:
        bad |= row_na(v)
    if not bad.any():
        return data, weights, 0
    if bad.all():
        raise FormulaError("every row has a missing covariate of the cured fraction")
    if weights is not None:
        w = numeric_vector(weights, "weights", allow_bool=False)
        weights = w[~bad] if len(w) == len(bad) else w
    return _Rows(data, ~bad), weights, int(np.count_nonzero(bad))


def _cure_design(tt, data, rows):
    """The design of the cured fraction on the rows of the fit, as a frame."""
    mf = model_frame(tt, data, na_action="pass")
    X, names, assign, contrasts = model_matrix(mf.terms, mf)
    keep = [j for j, c in enumerate(names) if c != "(Intercept)"]
    X, names = np.ascontiguousarray(X[rows][:, keep]), [names[j] for j in keep]
    check_collinear(X, names, "covariates of the cured fraction")
    return Frame(X=X, colnames=names, assign=np.asarray(assign)[keep], terms=mf.terms, xlevels=x_levels(tt, mf), contrasts=contrasts, kinds=_kinds(mf))


# ---------------------------------------------------------------------------------------------- the fit
class _Fit:
    """One maximum likelihood fit by the core; the sandwich variance over the clusters when robust."""

    def __init__(self, base, mixture, f, Xc, weights, cluster, init, max_iter, tol, robust):
        n, pl, pc = len(f.time), f.X.shape[1], Xc.shape[1]
        P = 2 + pl + len(base.shape) + pc
        if init is not None:
            init = np.ascontiguousarray(np.atleast_1d(init), dtype=np.float64)
            if len(init) != P:
                raise InvalidInputError(f"init must have {P} values (latency: intercept, covariates, shape parameters; cure: intercept, covariates)")
        code, C = (None, n) if cluster is None else codes_of(cluster)
        self.theta, V, info = np.empty(P), np.empty(P * P), FitInfo()
        R, U = (np.empty(P * P), np.empty(C * P)) if robust else (None, None)
        check(lib.sc_cure_fit2(n, pl, pc, base.code, base.aft, len(base.knots), base.knots if len(base.knots) else None, int(mixture), f.entry, f.time, f.status,
                               np.ascontiguousarray(f.X), Xc, weights, code, C, init, max_iter, tol, self.theta, V, R, U, ctypes.byref(info)), "cure model fit")
        self.var_model = V.reshape(P, P)
        self.var = R.reshape(P, P) if robust else self.var_model
        d = np.diag(self.var)
        # a fit whose estimates or standard errors are not finite is never reported as converged
        ok = np.isfinite(self.theta).all() and np.isfinite(d).all() and (d >= 0).all() and math.isfinite(info.loglik)
        self.loglik, self.iterations, self.converged = float(info.loglik), int(info.iterations), bool(info.converged and ok)
        self.flags, self.nevent = int(info.flags), int(info.n_events)


def _reading(e, xlevels, level):
    """One sentence for every effect on the cured fraction with p < 0.05; e: the rows of these effects."""
    keep = np.isfinite(e["p"])
    if not keep.any():
        return []
    keep &= np.nan_to_num(e["p"], nan=1.0) < 0.05
    if not keep.any():
        return ["Reading:", "  No covariate effect on the cured fraction reached p < 0.05."]
    out = ["Reading (effects with p < 0.05):"]
    ratio, ci = ratio_text(*(e[k][keep] for k in ("exp_estimate", "exp_lower", "exp_upper")))
    for name, r, text, interval in zip(pretty_terms(e["term"][keep], xlevels), e["exp_estimate"][keep], ratio, ci):
        who = (name.replace(": ", " (", 1) if ": " in name and " vs " in name else f"{name} (per one-unit increase") + ")"
        out.append(f"  - {who}: {'higher' if r > 1 else 'lower'} odds of being cured (OR {text}, {_render.pct(level)} CI {interval}).")
    return out


# ---------------------------------------------------------------------------------------------- the class
class CureFit(SurvXFit):
    """The result of :func:`cure`. Attributes: ``coefficients`` (the latency: intercept, covariates, shape parameters; then the cured fraction, with names
    that begin with "cure: "), ``vcov_matrix`` (robust when asked for; also ``vcov()``), ``vcov_model`` (inverse of the observed information), ``loglik``,
    ``n``, ``nevent``, ``iterations``, ``converged``, ``mixture`` (False: the non-mixture model), ``dist``, ``scale``, ``knots``, ``n_latency`` (number of
    coefficients of the latency), ``X`` and ``Xc`` (the designs of the latency and of the cured fraction), ``cure_terms``, ``weights``, ``cluster``,
    ``robust`` and the data."""
    _r_class = "CureFit"
    _slots = ("settings", "model_call", "terms", "xlevels", "contrasts", "coefficients", "vcov", "loglik", "n", "nevent", "iterations", "converged", "flags", "time",
              "status", "X", "dist", "scale", "dist_code", "aft", "entry", "knots", "mixture", "Xc", "cure_terms", "cure_xlevels", "cure_contrasts", "n_latency",
              "weights", "cluster", "robust", "vcov_model")

    simulate = simulator(step=False, competing=False)

    @property
    def _baseline(self):
        return Baseline(self.dist, self.scale, self.knots)

    def _method_keys(self):
        return [*(("boag1949", "berkson1952", "farewell1982") if self.mixture else ("yakovlev1996", "chen1999")), "lambert2007", "kalbfleisch2002",
                *distribution_keys(self.dist), *([] if self.entry is None else ["klein2003"]), *(["lin_wei1989"] if self.robust else []), "casella2002"]

    def _estimates(self, level):
        names, p, P, L = self.coefficients.names, self.X.shape[1], len(self.coefficients), self.n_latency
        role = ["baseline", *["beta"] * p, *["shape"] * (L - 1 - p), "cure_baseline", *["cure"] * (P - L - 1)]
        text = {"beta": "log time ratio (uncured)" if self.aft else "log hazard ratio (uncured)", "cure": "log odds ratio of being cured",
                "cure_baseline": "logit of the cured fraction"}
        return est_frame(None, names, role, [text.get(r, s) for r, s in zip(role, names)], self.coefficients.values, _core.se_of(self.vcov_matrix.values), level,
                         [r in ("beta", "cure") for r in role])

    def _nested_in(self, other):
        """What the comparison of nested models has to know besides the latency, or None."""
        if self.mixture != other.mixture:
            return "one is a mixture and the other a non-mixture cure model"
        lost = [t for t in self.cure_terms.term_labels if t not in other.cure_terms.term_labels]
        if lost:
            return f"the covariates {', '.join(lost)} of the cured fraction are missing from the larger model"
        if (self.weights is None) != (other.weights is None) or self.weights is not None and not np.array_equal(self.weights, other.weights):
            return "the two models have different case weights"
        return None

    def _anova_text(self):
        return f"{super()._anova_text()}; cured fraction: ~ {' + '.join(self.cure_terms.term_labels) or '1'}"

    def _designs(self, newdata=None):
        """The designs of the latency and of the cured fraction for new data, or those of the fit."""
        if newdata is None:
            return self.X, self.Xc
        X = sx_new_x(self._frame, some_rows(newdata))[0]
        miss = _absent([deparse(v) for v in delete_response(self.cure_terms).variables], Env(newdata, train=False))
        if miss:
            raise FormulaError("newdata does not have the variable(s) of the cured fraction: " + ", ".join(f"'{v}'" for v in miss))
        return X, sx_new_x(self._frame.cured, newdata)[0]

    def _predict(self, designs, at, type, se=False, level=0.95, average=False):
        """The estimates, or (with se) the estimates, standard errors and limits, as arrays with one row per row of the designs."""
        Xl, Xc = (np.ascontiguousarray(X, dtype=np.float64) for X in designs)
        base, nt, nr = self._baseline, len(at), 1 if average else len(Xl)
        V = self.vcov_matrix.values
        V = np.ascontiguousarray(V).reshape(-1) if se and np.isfinite(V).all() else None
        est, s = np.empty(nr * nt), np.full(nr * nt, np.nan)
        check(lib.sc_cure_predict(base.code, base.aft, len(base.knots), base.knots if len(base.knots) else None, Xl.shape[1], Xc.shape[1], int(self.mixture),
                                  self.coefficients.values, V, len(Xl), Xl, Xc, nt, at, TYPES.index(type), int(average), est, None if V is None else s), "predict")
        if not se:
            return est.reshape(nr, nt)
        z = upper_quantile(level)
        lower, upper = _core.cif_interval(est, s, z) if type in ("survival", "uncured", "cured") else _core.log_limits(est, s, z)
        return tuple(v.reshape(nr, nt) for v in (est, s, lower, upper))

    def _report(self, level, detail):
        e = estimates(self, level=level)
        out = [f"{'Mixture cure model' if self.mixture else 'Non-mixture (promotion time) cure model'}: latency {self._baseline.label}",
               f"  Subjects: {self.n}   events: {self.nevent}   censored: {self.n - self.nevent}{'' if self.entry is None else '   delayed entry: yes'}"]
        if self.weights is not None:
            out.append("  Model includes: case weights")
        if self.robust:
            out.append("  Standard errors: robust sandwich (Lin & Wei 1989)" if self.cluster is None else
                       f"  Standard errors: robust, clustered on {len(set(self.cluster.tolist()))} clusters (Lin & Wei 1989)")
        out += [f"  {'S(t) = pi + (1 - pi) S_u(t)' if self.mixture else 'S(t) = pi ^ F_u(t)'}, pi = cured fraction (logistic model), S_u = survival of the uncured",
                "", "Cured fraction"]
        try:
            means = [_core.col_means(X).reshape(1, -1) if X.shape[1] else np.empty((1, 0)) for X in (self.X, self.Xc)]
            est, _, lower, upper = (v[0] for v in self._predict(means, np.ones(1), "cured", True, level))
            out.append(f"  At the mean covariate values: {_render.num(est, 3)[0]} ({_render.pct(level)} CI {_render.ci_text(lower, upper, 3)[0]})")
        except SurvXError:
            pass
        of = lambda role: Table({k: e[k][e["role"] == role] for k in e.names})
        ec = of("cure")
        if len(ec["term"]):
            ec = Table({k: np.array([t.removeprefix("cure: ") for t in ec[k]], dtype=object) if k == "term" else ec[k] for k in ec.names})
            out += ["  Effect of covariates: odds ratio of being cured (OR)", *effect_lines(ec, "OR", level, self.cure_xlevels), *_reading(ec, self.cure_xlevels, level)]
        eb = of("beta")
        if len(eb["term"]):
            short, words = ("TR", "time ratio (TR)") if self.aft else ("HR", "hazard ratio (HR)")
            out += ["", f"Latency (subjects who are not cured): {words}", *effect_lines(eb, short, level, self.xlevels),
                    *reading_lines(e, self.xlevels, self.scale, "the event among the uncured", level)]
        if detail:
            out += ["", "Latency distribution (natural scale)", *natural_baseline(self, level, e)]
        out += ["", f"Fit: log-likelihood {self.loglik:.2f} | AIC {self.AIC():.2f} | BIC {self.BIC():.2f} | {len(self.coefficients)} parameters"]
        if detail:
            out += ["", "OR > 1: a higher chance of being cured; the cured fraction is identified only if follow-up is long enough",
                    "  for the survival curve to level off (check fit.plot()).",
                    "TR > 1 (latency): among the uncured the event happens later." if self.aft else "HR > 1 (latency): among the uncured the event occurs at a higher rate.",
                    'Predictions: fit.predict(newdata, times, type="survival" | "uncured" | "hazard"), and type="cured".']
        return [*out, *status_lines(self.converged, self.flags), "", *_render.method_lines(self._method_keys())]

    @public(type=TYPES)
    def predict(self, newdata=None, times=None, type="survival", se=False, level=0.95, average=False, cause=None):
        """Survival, hazard and cumulative hazard of the population, survival of the uncured, and the cured fraction.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            Covariate values, with the variables of both formulas; None: the rows of the fit.
        times : array-like or None
            Times; needed for every type except "cured", which does not depend on time.
        type : {"survival", "hazard", "uncured", "cured", "cumhaz"}
            "survival", "hazard" and "cumhaz" are those of the whole population, cured subjects included; "uncured" is the survival of the subjects who
            are not cured, and "cured" the cured fraction.
        se : bool
            Also standard errors (delta method) and pointwise limits: on the log(-log) scale for probabilities, on the log scale for the hazards.
        level : float
            Level of the limits.
        average : bool
            The mean over the rows of newdata in place of one row per row.

        Returns
        -------
        NamedMatrix, or with se a dict of est, se, lower and upper
            One row per row of newdata and one column per time.
        """
        single_cause(cause)
        if type == "cured":
            if times is not None:
                raise InvalidInputError('times is not used with type = "cured": the cured fraction does not depend on time')
            at, columns = np.ones(1), ["cured"]
        else:
            if times is None or not np.size(times):
                raise InvalidInputError("times must be given")
            at = np.ascontiguousarray(np.atleast_1d(times), dtype=np.float64)
            columns = [f"t={fmt.as_character_num(v)}" for v in at]
        out = self._predict(self._designs(newdata), at, type, se, level, average)
        return RList({k: NamedMatrix(v, None, columns) for k, v in zip(("est", "se", "lower", "upper"), out)}) if se else NamedMatrix(out, None, columns)

    @public(type=RESIDUALS)
    def residuals(self, type="martingale", cause=None):
        """Residuals, one value per row: "martingale" (events minus cumulative hazard of the population), "deviance" (made symmetric around 0) or
        "coxsnell" (the cumulative hazard at the own time, with entry minus that at entry)."""
        single_cause(cause)
        base, out = self._baseline, np.empty(self.n)
        check(lib.sc_cure_residuals(base.code, base.aft, len(base.knots), base.knots if len(base.knots) else None, self.X.shape[1], self.Xc.shape[1], int(self.mixture),
                                    self.coefficients.values, self.n, np.ascontiguousarray(self.X), self.Xc, self.time, self.entry, self.status,
                                    ("coxsnell", "martingale", "deviance").index(type), out), "residuals")
        return out

    @figure(omit=("interval", "shade", "alpha"))
    def plot(self, d, times=None, cured=True, percent=False, grid=False):
        """The fitted survival averaged over the subjects of the fit, with the Kaplan-Meier curve and the average cured fraction.

        The two curves should agree, and the Kaplan-Meier curve should level off near the dotted line. A curve that still falls at the end of the
        follow-up gives no information on a cured fraction: the line is then an extrapolation of the latency distribution. Case weights are not used
        in either curve.

        Parameters
        ----------
        times : array-like or None
            Times at which the fitted curve is computed; None: 200 times up to the last observed time.
        cured : bool
            The dotted line at the average cured fraction.
        percent, grid : bool
            Probabilities as percentages; light horizontal lines.
        reference : bool
            The Kaplan-Meier curve (with delayed entry if there is any).
        title, subtitle, xlab, ylab, caption : str or None
            Texts of the figure: a text replaces that of the package, None removes it.
        xlim, ylim, xticks, yticks, xscale, yscale
            Limits, ticks and scales of the axes.
        legend : bool or dict
            False: no legend; a dict sets loc, ncol, title, labels, order, lwd, fontsize.
        col, lty, lwd, marker
            Colour, line type, line width and marker of the fitted curve.
        ax, figsize, style
            Axes of matplotlib to draw on, size of a new figure in inches, and settings of matplotlib for this figure only.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        end = _core.reduce(_core.MAX, self.time)
        if times is None:
            at = _core.seq(0, end, 201)[1:]
        else:
            at = np.unique(np.asarray(times, dtype=np.float64))
            at = at[at > 0]
            if not len(at) or not np.isfinite(at).all():
                raise InvalidInputError("plot(): times must have at least one finite value larger than 0")
        S = self._predict(self._designs(), at, "survival", average=True)[0]
        share = float(self._predict(self._designs(), np.ones(1), "cured", average=True)[0, 0])
        d.texts(xlab="Time", ylab="Survival probability",
                subtitle=f"Fitted survival averaged over the subjects ({'mixture' if self.mixture else 'non-mixture'} cure model), with the Kaplan-Meier estimate")
        d.series(["cure model"])
        ax, = d.panels()
        axes_of_time(d, ax, at[-1], 1.02, percent, grid)
        t = value = np.empty(0)
        if d.on("reference"):
            from .hazard import event_counts
            et, dd, Y = event_counts(self.time, self.status, 1, self.entry)
            s = np.empty(len(et))
            check(lib.sc_np_curve_inc(len(et), dd, Y, 2, s), "survival curve")
            t, value = np.r_[0.0, et], np.r_[1.0, s]
            keep = t <= at[-1]
            t, value = t[keep], value[keep]
            if t[-1] < min(at[-1], end):                                            # the step curve goes on to the last observed time
                t, value = np.r_[t, min(at[-1], end)], np.r_[value, value[-1]]
            d.entries["Kaplan-Meier"], = ax.plot(t, value, color="#737373", linewidth=1.2, linestyle=(0, (4, 2)), drawstyle="steps-post", zorder=1.8)
        d.line(ax, 0, np.r_[0.0, at], np.r_[1.0, S])
        if cured:
            colour = ax.lines[-1].get_color()
            d.entries["cured fraction"], = ax.plot([0, at[-1]], [share, share], color=colour, linewidth=1.0, linestyle=(0, (1, 1.4)), zorder=1.7)
        return Table({"curve": np.array(["cure model"] * (len(at) + 1) + ["Kaplan-Meier"] * len(t) + ["cured fraction"] * (2 if cured else 0), dtype=object),
                      "time": np.r_[0.0, at, t, [0, at[-1]] if cured else []], "surv": np.r_[1.0, S, value, [share, share] if cured else []]})


# ---------------------------------------------------------------------------------------------- the function
@public(type=KINDS)
def cure(formula, data, cure=None, baseline="weibull", scale=None, type="mixture", df=3, knots=None, cuts=None, weights=None, robust=False, init=None, max_iter=200, tol=1e-10):
    """Cure models: survival with a cured fraction.

    A part of the population, the cured fraction, never has the event; the others have it after a time with a parametric distribution, the latency.
    Covariates act on the two parts separately. Mixture models (Boag 1949; Berkson and Gage 1952; Farewell 1982) and non-mixture or promotion time models
    (Yakovlev and Tsodikov 1996; Chen, Ibrahim and Sinha 1999), with delayed entry, case weights and a robust variance.

    Use it when the Kaplan-Meier curve levels off clearly above 0 with long follow-up. Without a plateau the cured fraction is not identified and the
    model extrapolates: use :func:`parsurv` or :func:`cox`.

    Parameters
    ----------
    formula : str
        ``"Event(time, status) ~ covariates"`` of the latency, or with ``Event(time, status, entry)``; ``cluster(id)`` gives a robust variance over the
        groups. strata(), frailty(), tt() and offset() are not available.
    data : data frame or dict of columns
        The data. Rows with a missing value in a variable of either formula are left out.
    cure : str or None
        One-sided formula of the cured fraction, such as ``"~ age + stage"``; None: the covariates of formula; ``"~ 1"``: one fraction for all.
    baseline : str
        Distribution of the latency: "weibull", "exponential", "gompertz", "lognormal", "loglogistic", "gengamma", "rp" (spline) or "pwexp".
    scale : {"PH", "AFT"} or None
        Scale of the latency covariates, as in :func:`parsurv`.
    type : {"mixture", "nonmixture"}
        "mixture": S(t) = pi + (1 - pi) Su(t); "nonmixture": S(t) = pi ^ (1 - Su(t)). pi is the cured fraction in both.
    df, knots, cuts
        Spline ("rp") and piecewise exponential ("pwexp") latencies, as in :func:`parsurv`; without effect for the others.
    weights : array-like or None
        Case weights, one non-negative number per row of data. With weights that are not counts use robust=True.
    robust : bool
        The sandwich variance of Lin and Wei (1989). It is used without asking when the formula has cluster().
    init : array-like or None
        Starting values in the order of ``fit.coef()``.
    max_iter : int
        Largest number of Newton-Raphson iterations.
    tol : float
        Iteration stops when the relative change of the log-likelihood is below tol.

    Returns
    -------
    CureFit
        With ``summary()``, ``coef()``, ``vcov()``, ``confint()``, ``logLik()``, ``AIC()``, ``BIC()``, ``predict(newdata, times, type)``, ``residuals(type)``,
        ``plot()``, ``anova(larger)``, ``update("~ . - x", cure="~ 1")`` and ``to_frame()``.

    Notes
    -----
    pi = expit(g'z): exp(g) is the odds ratio of being cured. The other coefficients are log hazard ratios (PH) or log time ratios (AFT) among the uncured;
    in the non-mixture model they describe the timing distribution. The likelihood is maximised by Newton-Raphson; with covariates of the cured fraction it
    can have several maxima, so that without init the fit starts from three points and the best converged one is kept. With delayed entry every
    contribution is divided by the survival at entry. Data without a censored subject have no information on a cured fraction and are refused. Collinear
    covariates stop the fit with their names. Sources: ``sx_references("cure")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(6)
    >>> age, stage = r.normal(size=400), r.integers(0, 2, 400)
    >>> cured = r.uniform(size=400) < 1 / (1 + np.exp(1.2 * stage - 0.5))
    >>> event = np.where(cured, np.inf, 2 * np.exp(-0.3 * age) * r.weibull(1.3, 400))
    >>> censored = r.uniform(0, 10, 400)
    >>> data = {"time": np.minimum(event, censored), "status": (event <= censored).astype(int), "age": age, "stage": stage}
    >>> fit = survx.cure("Event(time, status) ~ age", data, cure="~ stage")
    >>> fit.coef().names
    ['(Intercept)', 'age', 'log(shape)', 'cure: (Intercept)', 'cure: stage']
    >>> fit.predict({"age": [0, 0], "stage": [0, 1]}, type="cured").shape                   # the cured fraction of the two stages
    (2, 1)
    """
    given = {"cure": cure, "baseline": baseline, "scale": scale, "type": type, "df": df, "knots": knots, "cuts": cuts, "weights": weights, "robust": robust, "init": init,
             "max_iter": max_iter, "tol": tol}
    dist = distribution(baseline)
    scale = effect_scale(dist, scale)
    used, removed, tc = data, 0, None
    if cure is not None:
        tc = _cure_terms(cure, data)
        used, weights, removed = _complete(tc, data, weights)
    f = sx_frame(formula, used, entry_ok=True, what="cure()", specials_ok=True)
    if f.strata is not None:
        raise InvalidInputError("strata() is not available in cure(): give the stratum variable as a covariate of the latency and of the cured fraction (cure = ~ ...), "
                                "or fit cure() separately in each stratum")
    if (f.status > 1).any():
        raise InvalidInputError("cure() is for one event (status 0/1)")
    if (f.time <= 0).any():
        raise InvalidInputError("times must be positive for parametric models")
    if (f.status == 1).all():
        raise InvalidInputError("cure(): every subject has the event; without censored subjects there is no information on a cured fraction (its estimate is 0). Use parsurv()")
    c = _cure_design(delete_response(f.terms) if tc is None else tc, used, f.mf.rows)
    w = case_weights(weights, f)
    cluster = None if f.cluster is None else _labels(f.cluster)
    robust = bool(robust) or cluster is not None
    base = Baseline(dist, scale, baseline_knots(dist, f.time, f.status, df, knots, cuts))
    frame = light_frame(f)
    frame.cured = c
    r = _Fit(base, type == "mixture", f, c.X, w, cluster, init, int(max_iter), float(tol), robust)
    names = ["(Intercept)", *f.colnames, *base.shape, "cure: (Intercept)", *(f"cure: {k}" for k in c.colnames)]
    defaults = {"cure": None, "baseline": "weibull", "scale": None, "type": "mixture", "df": 3, "knots": None, "cuts": None, "weights": None, "robust": False, "init": None,
                "max_iter": 200, "tol": 1e-10}
    record = Record("cure", {"formula": formula, **given, "scale": scale}, removed=len(f.mf.omitted) + removed)
    return CureFit(settings=record, _record=record, model_call=_call_text("cure", formula, given, defaults), _data=data, _call=(globals()["cure"], formula, given),
                   _frame=frame, terms=f.terms, xlevels=f.xlevels, contrasts=f.contrasts, X=f.X, coefficients=NamedVector(r.theta, names),
                   vcov=NamedMatrix(r.var, names), vcov_model=NamedMatrix(r.var_model, names), loglik=r.loglik, n=len(f.time), nevent=r.nevent, iterations=r.iterations,
                   converged=r.converged, flags=r.flags, time=f.time, status=f.status, dist=dist, scale=scale, dist_code=base.code, aft=base.aft, entry=f.entry,
                   knots=base.knots, mixture=type == "mixture", Xc=c.X, cure_terms=c.terms, cure_xlevels=c.xlevels, cure_contrasts=c.contrasts,
                   n_latency=1 + f.X.shape[1] + len(base.shape), weights=w, cluster=cluster, robust=robust)
