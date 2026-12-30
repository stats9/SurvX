"""predictive_bound(): port of r/R/zzj-predictive-bound.R, lower predictive bounds for the time to an event. The calibration and the bounds come from the core
(sc_lpb_calibrate, sc_lpb_bounds; survcore/lpb.hpp)."""
import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import AUTO, public
from ._crossfit import complete_data, folds_of
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._rvalues import column_names
from ._formula import some_rows, sx_frame
from ._lib import lib
from ._models import SurvXFit, own_cause
from ._plot._curves import percent_text
from ._plot._figure import figure
from ._references import TOPICS
from ._result import Result
from ._rlang import Call, Sym, call_name, deparse, parse_formula
from ._rng import resolve_seed
from ._settings import Record
from ._sources import n_rows, rows_of, subjects
from .coherent import _curve, _parts
from .cox import CoxFit, cox
from .csc import csc
from .fg_path import SurvXFGPath
from .finegray import FineGrayFit, fg
from .nonparametric import km
from .parametric import ParSurvFit
from .results import Table

METHODS = ("aipcw", "ipcw", "cor")
LEVELS = ("ipcw", "aipcw", "cor")                   # the order of the levels that the core gives
LABELS = ("IPCW", "AIPCW", "COR")
REFUSED = {"coef": "use coef() of the model it is built on", "vcov": "use vcov() of the model it is built on",
           "confint": "the bound is a one-sided prediction bound, not a confidence interval", "logLik": "there is no likelihood",
           "residuals": "use residuals() of the model it is built on", "update": "call predictive_bound() again",
           "model.matrix": "use model.matrix() of the model it is built on"}
DESIGN = (("entry", "delayed entry"), ("weights", "case weights"), ("strata", "strata"), ("cluster", "clusters"))
ANY, CENSORED = ".pb_any", ".pb_cens"               # the columns of the events of the two Cox models


# ---------------------------------------------------------------------------------------------- the three curves on the grid
def _refuse(fit):
    why = [text for name, text in DESIGN if getattr(fit, name, None) is not None]
    if why:
        raise InvalidInputError(f"predictive_bound() is defined for independent subjects followed from time 0 (Farina et al. 2026); the model has {', '.join(why)}. Fit the model "
                                "without it, or use another way to quantify the uncertainty of a prediction")


def _curves(fit, cause, d, grid):
    """The causes of the model, the part of the cause of interest and the incidences of every cause on the grid."""
    parts = _parts_named(fit)
    causes = [k for _, k, _ in parts]
    if cause not in causes:
        raise InvalidInputError(f"the model holds no cumulative incidence of cause {cause}")
    return parts[causes.index(cause)], causes.index(cause), [np.ascontiguousarray(_curve(p, d, grid)) for p in parts]


def _survival(main, own, curves, survival, d, grid, competing):
    """The survival function of the time to any event."""
    if survival is not None:
        if not isinstance(survival, (CoxFit, ParSurvFit)):
            raise InvalidTypeError("survival = takes a model of the all-cause survival function fitted by cox() or parsurv(); an object of class "
                                   f"'{getattr(survival, '_r_class', None) or type(survival).__name__}' is not one")
        _refuse(survival)
        return np.ascontiguousarray(survival.predict(d, times=grid, type="survival").values), f"survival model: {survival._r_class}"
    if len(curves) > 1:
        total = curves[0]
        for F in curves[1:]:
            total = _ew.ew(_ew.ADD, total, F)
        S = _ew.ew(_ew.SUB, 1.0, total)
        if (S < -1e-3).any():                       # incidences that add up to slightly more than 1 (rounding of the model) are tolerated
            raise InvalidInputError("the model gives cumulative incidences that add up to more than 1 for some subjects (by more than 0.001): the survival function is not defined. "
                                    "Give survival = (a cox() model of the time to any event)")
        return _ew.ew(_ew.PMAX, S, 1e-8), "one minus the sum of the cumulative incidences of the model"
    if competing:
        raise InvalidInputError(f"the calibration data have events of other causes and the model holds only cause {main[1]}: give the all-cause survival function as survival = "
                                "(a cox() model of the time to any event)")
    return _ew.ew(_ew.PMAX, _ew.ew(_ew.SUB, 1.0, curves[own]), 1e-8), "one minus the cumulative incidence (one event type)"


def _censoring(censoring, fit, d, n, grid):
    """The survival function of the censoring time: Kaplan-Meier of the training rows of the model, or the model given."""
    if censoring is None or isinstance(censoring, str) and censoring == "km":
        k = km("Event(time, cens) ~ 1", {"time": fit.time, "cens": (np.asarray(fit.status) == 0).astype(np.int32)})
        c, = k.curves.values()
        return np.ascontiguousarray(np.tile(_core.step_at(c["time"], c["surv"], grid, 1.0), (n, 1))), "Kaplan-Meier of the censoring times of the training data"
    if isinstance(censoring, CoxFit):
        _refuse(censoring)
        return np.ascontiguousarray(censoring.predict(d, times=grid, type="survival").values), "Cox model of the censoring time"
    raise InvalidInputError('censoring must be "km" or a cox() model of the censoring time (status 0 as the event)')


def _incidence(incidence, cause, d, grid, tm, st):
    """The outcome model of the calibration when it is not the model of the bounds: a model of the population of the calibration data."""
    parts = _parts_named(incidence)
    if cause not in [k for _, k, _ in parts]:
        raise InvalidInputError(f"the model given as incidence holds no cumulative incidence of cause {cause}")
    if len(tm) == len(incidence.time) and np.array_equal(tm, incidence.time) and np.array_equal(st, incidence.status):
        warn("data holds the subjects that the model given as incidence was fitted to: fit it to other subjects of the same population")
    main, own, curves = _curves(incidence, cause, d, grid)
    if not np.isfinite(curves[own]).all():
        raise InvalidInputError("the model given as incidence gave missing predictions for data")
    return main, own, curves


def _parts_named(fit):
    """The causes that the model holds; a model without cumulative incidences is refused by name."""
    try:
        return _parts(fit, None)
    except SurvXError as e:
        raise type(e)(str(e).replace("cif_coherent()", "predictive_bound()")) from None


def _bounds(grid, F, level):
    out = np.empty(len(F))
    check(lib.sc_lpb_bounds(len(F), len(grid), grid, F, 1, np.array([level]), out), "predictive bounds")
    return out


# ---------------------------------------------------------------------------------------------- the class
class SurvXPredictiveBound(Result):
    """The result of :func:`predictive_bound`. Attributes: ``beta_hat`` (the calibrated level of the chosen method), ``beta_all`` (the levels of "ipcw", "aipcw"
    and "cor"), ``beta``, ``mean_ipcw``, ``mean_aipcw`` and ``coverage_cor`` (the calibration curves), ``bound`` (the bound of every calibration subject),
    ``fit`` (the model), ``alpha``, ``horizon``, ``cause``, ``n``, ``n_event``, ``n_censored`` and ``split_n`` (sizes of the training and the calibration
    sample when the function split the data)."""
    _r_class = "SurvXPredictiveBound"
    _slots = ("settings", "model_call", "fit", "part", "grid", "beta", "mean_ipcw", "mean_aipcw", "coverage_cor", "method", "beta_hat", "beta_all", "alpha", "horizon", "cause", "n",
              "n_event", "n_censored", "survival_source", "censoring_source", "incidence_source", "bound", "split_n")

    def _undefined_text(self, generic):
        if generic in REFUSED:
            return f"{generic}() is not defined for a predictive bound: {REFUSED[generic]}"
        if generic == "simulate":
            return "simulate() is not defined for a predictive bound, which is not a model of the event times; use simulate() of a fitted model or sim_surv()"
        return super()._undefined_text(generic)

    def _method_keys(self):
        return list(TOPICS["predictive_bound"])

    def __repr__(self):
        real = lambda v: fmt.format_real([v])[0]
        return "\n".join([f"Lower predictive bound, level {percent_text(_ew.ew(_ew.SUB, 1.0, self.alpha))}, cause {self.cause}, horizon {real(self.horizon)}",
                          f"Method: {self.method}; calibrated level beta = {real(self.beta_hat)}",
                          f"Calibration: {self.n} subjects, {self.n_event} events of the cause, {self.n_censored} censored",
                          f"Model: {self.part[2]}", *([f"Outcome model: {self.incidence_source}"] if self.incidence_source is not None else []), f"Survival: {self.survival_source}", f"Censoring: {self.censoring_source}"])

    def summary(self):
        """A table with the calibrated level of every method and the method that was chosen."""
        return Table({"method": np.array(LEVELS, dtype=object), "beta": self.beta_all, "chosen": np.array([m == self.method for m in LEVELS])})

    def to_frame(self):
        """The calibration curves as a pandas data frame: ``beta``, ``mean_ipcw``, ``mean_aipcw``, ``coverage_cor``."""
        return self._curves().to_frame()

    def _curves(self):
        return Table({k: getattr(self, k) for k in ("beta", "mean_ipcw", "mean_aipcw", "coverage_cor")})

    def nobs(self):
        """The number of calibration subjects."""
        return self.n

    def formula(self):
        """The formula of the model that the bound is built on."""
        return self.fit.formula()

    @public()
    def predict(self, newdata, cause=None):
        """The lower predictive bound of new subjects.

        Parameters
        ----------
        newdata : data frame or dict of columns
            The covariates of the model, one row for each subject.
        cause : int, optional
            Only the cause of the bound is available.

        Returns
        -------
        numpy.ndarray
            One time per row: the event of interest does not happen before it with probability at least 1 - alpha.
        """
        own_cause(self.cause, cause)
        F = np.ascontiguousarray(_curve(self.part, some_rows(newdata), self.grid))
        if not np.isfinite(F).all():
            raise InvalidInputError("the model gave missing predictions for newdata")
        return _bounds(self.grid, F, self.beta_hat)

    @figure(omit=("shade", "interval"))
    def plot(self, d, chosen=True):
        """The mean of the estimating function of the three methods over the levels beta; the calibrated level is the last one at which a curve is not below 0.

        Parameters
        ----------
        chosen : bool
            The vertical line at the calibrated level of the chosen method.
        reference : bool
            The horizontal line at 0.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        real, aim = (lambda v: fmt.format_real([v])[0]), _ew.ew(_ew.SUB, 1.0, self.alpha)
        curves = [self.mean_ipcw, self.mean_aipcw, _ew.ew(_ew.SUB, self.coverage_cor, aim)]
        d.series(LABELS)
        ax, = d.panels()
        d.reference_line(ax, y=0)
        if chosen:
            ax.axvline(self.beta_hat, color="#4D4D4D", linewidth=0.9, linestyle=(0, (4, 2, 1, 2)), zorder=0.6)
        for i, y in enumerate(curves):
            d.line(ax, i, self.beta, y)
        d.texts(title="Calibration of the lower predictive bound", subtitle=f"{percent_text(aim)} bound, cause {self.cause}, horizon {real(self.horizon)}",
                xlab="Level beta of the nested bounds", ylab="Mean estimating function (calibrated where it leaves 0)",
                caption=f"Chosen method: {self.method} (beta = {real(self.beta_hat)}{', vertical line' if chosen else ''}); IPCW and AIPCW: mean of the estimating function; COR: mean coverage minus {real(aim)}; n = {self.n}")
        return Table({"curve": np.repeat(np.array(LABELS, dtype=object), len(self.beta)), "beta": np.tile(self.beta, 3), "value": np.concatenate(curves)})


# ---------------------------------------------------------------------------------------------- the calibration
def _one(v, name):
    a = np.asarray(v)
    return float(a.reshape(-1)[0]) if a.size == 1 and a.dtype.kind in "iuf" else float("nan")


def _run(fit, data, time, status, cause, alpha, horizon, method, survival, censoring, beta, incidence=None):
    if not isinstance(fit, SurvXFit) and not hasattr(fit, "_r_class"):
        raise InvalidTypeError(f"fit must be a model of the cumulative incidence fitted by fg(), csc(), directcif(), rforest() or fg_path(); an object of class '{type(fit).__name__}' is not one")
    _refuse(fit)
    if incidence is not None:
        if not isinstance(incidence, SurvXFit) and not hasattr(incidence, "_r_class"):
            raise InvalidTypeError("incidence must be a model of the cumulative incidence fitted by csc(), fg(), directcif(), rforest() or fg_path(); an object of class "
                                   f"'{type(incidence).__name__}' is not one")
        _refuse(incidence)
    if cause is None:
        cause = fit.cause if isinstance(fit, (FineGrayFit, SurvXFGPath)) else 1
    cause = int(cause)
    _parts_named(fit)                               # a model without cumulative incidences is named before its outcome is read
    if incidence is not None:
        _parts_named(incidence)
    tm, st, d, _, _ = subjects({"model": fit} if incidence is None else {"model": fit, "incidence": incidence}, time, status, data)
    if len(tm) == len(fit.time) and np.array_equal(tm, fit.time) and np.array_equal(st, fit.status):
        warn("data holds the subjects that the model was fitted to: the bounds are calibrated on the training data and their level is not guaranteed. Give data that were not used for "
             "the fit, or a formula with split = ")
    grid = np.unique(np.concatenate([[0.0], tm[tm < horizon], [horizon]]))
    main, own, curves = _curves(fit, cause, d, grid)
    nuisance = (main, own, curves) if incidence is None else _incidence(incidence, cause, d, grid, tm, st)       # the outcome model
    S, survival_source = _survival(*nuisance, survival, d, grid, bool((~np.isin(st, (0, cause))).any()))
    G, censoring_source = _censoring(censoring, fit if incidence is None else incidence, d, len(tm), grid)
    s3 = np.where(st == 0, 0, np.where(st == cause, 1, 2)).astype(np.int32)
    nb, F = len(beta), curves[own]
    w, u, c, best = np.empty(nb), np.empty(nb), np.empty(nb), np.zeros(3, dtype=np.int32)
    rc = lib.sc_lpb_calibrate(len(tm), len(grid), grid, tm, s3, F, None if incidence is None else nuisance[2][nuisance[1]], S, G, nb, beta, alpha, 1, w, u, c, best)
    if rc == -3:
        raise InvalidInputError("a predicted cumulative incidence, survival or censoring probability left (0, 1]: the censoring survival function reaches 0 before the horizon, or the "
                                "model gives incidences that add up to more than 1. Lower the horizon or use cif_coherent() curves")
    check(rc, "calibration of the predictive bound")
    if (best < 0).any():
        raise InvalidInputError("no level of beta satisfies the calibration condition: the model or the calibration data give no valid bound")
    levels = beta[best]
    chosen = float(levels[LEVELS.index(method)])
    return dict(fit=fit, part=main, grid=grid, beta=beta, mean_ipcw=w, mean_aipcw=u, coverage_cor=c, method=method, beta_hat=chosen, beta_all=levels, alpha=alpha, horizon=horizon, cause=cause,
                n=len(tm), n_event=int(np.count_nonzero(s3 == 1)), n_censored=int(np.count_nonzero(s3 == 0)), survival_source=survival_source, censoring_source=censoring_source,
                incidence_source=None if incidence is None else nuisance[0][2],
                bound=_bounds(grid, F, chosen))


def _split(formula, data, split, model, cause, censoring, seed):
    """The models of the training part and the calibration part; the folds come from the core and are balanced by the event status."""
    node = parse_formula(formula)
    left = node.args[0] if len(node.args) == 2 else None
    if not isinstance(left, Call) or call_name(left) != "Event" or len(left.args) != 2:
        raise InvalidInputError("the left-hand side of the formula must be Event(time, status)")
    formula, d = complete_data(formula, data)      # the dot written out: the models of any event and of the censoring must not see the outcome as a covariate
    f, n = sx_frame(formula, d), n_rows(d)
    if len(f.time) != n:
        raise InvalidInputError(f"a term of the formula has no value in {n - len(f.time)} row(s) where data has no missing value, for example the logarithm of a negative number: remove these "
                                "rows or make the variable a column of data")
    # one fold of K when the share is 1/K (K a whole number); otherwise 20 folds, so that the share is met to the nearest 5%
    K, take = int(_ew.ew(_ew.ROUND, _ew.ew(_ew.DIV, 1.0, split))), 1
    if K < 2 or _ew.ew(_ew.ABSDIFF, _ew.ew(_ew.MUL, K, split), 1.0) > 1e-8:
        K, take = 20, min(max(int(_ew.ew(_ew.ROUND, _ew.ew(_ew.MUL, 20.0, split))), 1), 19)
    held = folds_of(f.status, None, K, seed) <= take
    train, calib, st = rows_of(d, np.flatnonzero(~held)), rows_of(d, np.flatnonzero(held)), f.status[~held]
    node = parse_formula(formula)

    def other(name, event):
        """A Cox model of the training data whose event is any event or the censoring."""
        lhs = Call("Event", [node.args[0].args[0], Sym(name)])
        return cox(deparse(Call("~", [lhs, node.args[1]])), {**{str(k): train[k] for k in column_names(train)}, name: event.astype(np.int32)})
    fit = csc(formula, train) if model == "csc" else fg(formula, train, cause=cause)
    return fit, calib, other(ANY, st > 0) if model == "fg" else None, other(CENSORED, st == 0) if isinstance(censoring, str) and censoring == "cox" else censoring, (len(st), n - len(st))


@public(method=METHODS, model=("csc", "fg"))
def predictive_bound(fit, data, time=None, status=None, cause=None, alpha=0.1, *, horizon, method="aipcw", survival=None, censoring="km", beta=None, split=None, model="csc", rng=None, incidence=None):
    """Lower predictive bound for the time to an event.

    For each subject, a time below which the event does not happen with probability at least 1 - alpha, calibrated on a separate sample so that the guarantee
    holds in finite samples whatever the working model (Farina et al. 2026). The bound is built from the predicted cumulative incidence of any model; the
    level of that curve is calibrated on data that were not used to fit the model, with censoring and competing causes taken into account.

    Use it when a statement about one subject is needed ("at least 1 year with probability 90%"). For an interval of the risk itself use ``predict()`` of
    :func:`fg` or :func:`cif_coherent`.

    Parameters
    ----------
    fit : str or fit
        Either a formula "Event(time, status) ~ covariates" together with ``split`` (the function splits the data and fits the model), or a model of the
        cumulative incidence fitted to the training data: :func:`csc`, :func:`fg`, :func:`directcif`, :func:`rforest` or
        :func:`fg_path`.
    data : data frame or dict of columns
        With a fitted model: the calibration data, subjects that were not used for the fit. With a formula: all the data.
    time, status : str or array-like, optional
        The outcome in ``data`` (0 censored, 1, 2, ... causes). None: the response of the formula of the model.
    cause : int, optional
        The cause of interest. None: the cause of an :func:`fg` fit, else 1.
    alpha : float
        Miscoverage: the bound holds with probability at least 1 - alpha.
    horizon : float
        The bounds are searched in [0, horizon]; a bound equal to the horizon means that the model gives no earlier one. It is required: it is a choice of the
        question.
    method : {"aipcw", "ipcw", "cor"}
        Augmented inverse probability of censoring weights, the weights alone, or the calibrated outcome regression.
    survival : fit, optional
        A :func:`cox` or :func:`parsurv` model of the time to any event, needed when the model holds only the cause of interest and the data have others.
    censoring : "km", "cox" or a cox() fit
        The survival function of the censoring time: Kaplan-Meier of the training data, or a :func:`cox` model with status 0 as the event; "cox" (with a
        formula) lets the function fit it.
    beta : array-like, optional
        Increasing levels in [0, 1] that are searched, starting at 0. None: 0, 0.005, ..., 1.
    split : float, optional
        With a formula: the share of the data used for the calibration. A share 1/K takes one of K folds balanced by status, any other share is met to the
        nearest 5%.
    model : {"csc", "fg"}
        With a formula: the model that is fitted. "fg" adds a Cox model of the time to any event.
    rng : int or numpy.random.Generator
        Required with a formula, for the split. A number up to 2**31 - 1 gives the split of R with ``rng = "core"`` and that seed.
    incidence : fit, optional
        A second model of the cumulative incidence, fitted to other subjects of the population of the calibration data. It is needed when ``fit`` was developed
        in another population: ``fit`` then only defines the bounds, and ``incidence`` is the outcome model of "aipcw" and "cor" (and gives the training
        data of "km"). None: ``fit``, with a warning ("aipcw" and "cor") that says what the level rests on, because the function cannot see where ``fit`` was
        developed. ``incidence=fit`` states that ``fit`` belongs to the population of the calibration data: the same result, without the warning. Refused with a formula.

    Returns
    -------
    SurvXPredictiveBound
        ``predict(newdata)`` gives the bounds, ``summary()`` the calibrated levels, ``to_frame()`` the calibration curves, ``plot()`` their figure.
        ``coef()``, ``confint()`` and the like stop with a message.

    Notes
    -----
    The bounds are nested: L(beta) is the first time at which the predicted incidence reaches beta, or the horizon. The chosen beta is the largest one at which
    the mean of the estimating function over the calibration data is not negative (a mean within 1e-12 of 0 counts as 0). With competing risks the event time is
    infinite when another cause comes first (Ezzatabadipour and Delino, submitted).

    Subjects must be independent and followed from time 0, the censoring independent of the event time given the covariates, and the calibration data a random
    sample of the population of the new subjects. The guarantee is an average over that population and is conditional on the training data, not a statement
    about every covariate value. A poor model gives valid but early bounds. Models with delayed entry, weights, strata or clusters are refused; a model with
    offset() is accepted, not a formula with offset() and split.
    Calibration on the training data gives a warning. With coarse times the bounds are conservative.

    A model from another population: the curve that defines the bounds may be wrong. The augmented method is valid when either the censoring model or the outcome
    model is correct for the calibration data. Without ``incidence`` the model ``fit`` is also the outcome model, so that only the censoring model protects the level;
    give a model fitted to a training part of the new population as ``incidence`` and a censoring model of the same part. The calibration corrects the level, not the
    order of the subjects: when ``fit`` does not separate the subjects of the new population, the bounds are not longer than one bound common to all.

    There is no other published code to compare with. In a simulation with a known truth (10 replications of each setting, 1000 training and 300 or 1000
    calibration subjects) the mean coverage of the 90% bounds was 0.898 to 0.907 and of the 80% bounds 0.792 to 0.810; a single replication can fall a little
    below the level. For a model from another population with a censoring model that ignores a covariate (12 replications, 80% bounds) it was 0.81 with ``incidence``,
    0.68 without it and 0.73 for "ipcw". Sources: ``sx_references("predictive_bound")``.

    Examples
    --------
    >>> import numpy as np, survx
    >>> def sample(n, seed):
    ...     r = np.random.default_rng(seed)
    ...     x = r.normal(size=n)
    ...     a, b, c = r.exponential(2.5 * np.exp(-0.5 * x)), r.exponential(3.3, n), r.exponential(6.7, n)
    ...     time = np.minimum(np.minimum(a, b), c)
    ...     return {"x": x, "time": time, "status": np.where(time == c, 0, np.where(time == a, 1, 2))}
    >>> fit = survx.csc("Event(time, status) ~ x", sample(800, 1))
    >>> pb = survx.predictive_bound(fit, sample(800, 2), alpha=0.1, horizon=4, incidence=fit)      # fit is from the same population
    >>> L = pb.predict({"x": [-1, 0, 1]})
    >>> bool(L[0] > L[1] > L[2])
    True
    >>> survx.predictive_bound("Event(time, status) ~ x", sample(800, 3), horizon=4, split=0.5, rng=1).split_n
    (399, 401)

    A model from another population, with local models of the outcome and of the censoring:

    >>> other = sample(800, 4)
    >>> other["time"] = 2 * other["time"]
    >>> old = survx.csc("Event(time, status) ~ x", other)
    >>> cens = survx.cox("Event(time, status == 0) ~ x", sample(800, 1))
    >>> survx.predictive_bound(old, sample(800, 2), horizon=4, incidence=fit, censoring=cens).incidence_source
    'cause-specific Cox'
    """
    if horizon is None:
        raise InvalidInputError("give the horizon, one positive number: the bounds are searched in [0, horizon] (horizon = )")
    tau, a = _one(horizon, "horizon"), _one(alpha, "alpha")
    if not 0 < tau < float("inf"):
        raise InvalidInputError("give the horizon, one positive number: the bounds are searched in [0, horizon] (horizon = )")
    if not 0 < a < 1:
        raise InvalidInputError("alpha must be a number between 0 and 1")
    if beta is None:
        levels = _core.seq(0.0, 1.0, 201)
    else:
        levels = np.asarray(beta)
        if levels.ndim != 1 or levels.dtype.kind not in "iuf" or len(levels) < 2 or not ((levels >= 0) & (levels <= 1)).all() or (levels[1:] <= levels[:-1]).any() or levels[0] != 0:
            raise InvalidInputError("beta must be increasing levels in [0, 1] that start at 0")
        levels = np.ascontiguousarray(levels, dtype=np.float64)
    if cause is not None and np.size(cause) != 1:
        raise InvalidInputError("cause must be one whole number, 1 or larger")
    cause = None if cause is None else int(np.asarray(cause).reshape(-1)[0])
    seed = source = sizes = None
    given = dict(fit=fit if isinstance(fit, str) else getattr(fit, "_r_class", None), time=time if isinstance(time, str) else None, status=status if isinstance(status, str) else None,
                 cause=cause, alpha=a, horizon=tau, method=method, survival=getattr(survival, "_r_class", None), censoring=censoring if isinstance(censoring, str) else getattr(censoring, "_r_class", None),
                 beta=None if beta is None else levels, split=split, model=model, rng=None, incidence=getattr(incidence, "_r_class", None))
    if isinstance(fit, str):
        if split is None:
            raise InvalidInputError("a formula needs split = , the share of the data kept for the calibration (for example 0.5); or fit the model to the training data and give it")
        if survival is not None:
            raise InvalidInputError("survival = is used with a fitted model; with a formula the all-cause model is fitted by the function")
        if incidence is not None:
            raise InvalidInputError("incidence = is used with a fitted model from another population; with a formula the model is fitted to the training part of data and is its own outcome model")
        share = _one(split, "split")
        if not 0 < share < 1:
            raise InvalidInputError("split must be a number between 0 and 1 (the share used for the calibration)")
        if not (isinstance(censoring, str) and censoring in ("km", "cox") or censoring is None or isinstance(censoring, CoxFit)):
            raise InvalidInputError('censoring must be "km", "cox" (fitted by the function), or a cox() model of the censoring time (status 0 as the event)')
        seed, source = resolve_seed(rng), "generator" if isinstance(rng, np.random.Generator) else "user"
        fit, data, survival, censoring, sizes = _split(fit, data, share, model, 1 if cause is None else cause, censoring, seed)
    elif split is not None:
        raise InvalidInputError("split = is used with a formula; a fitted model was already fitted to the training data: give the calibration data as data")
    out = _run(fit, data, time, status, cause, a, tau, method, survival, censoring, levels, incidence)
    if incidence is None and sizes is None and method != "ipcw":
        warn(f'the model given as fit is also the outcome model of method = "{method}". If it was developed in another population, the level rests on '
             f"{'the censoring model alone' if method == 'aipcw' else 'a model that may be wrong there'}: give a model fitted to other subjects of the population of data as incidence. "
             "If it was fitted in that population, incidence = fit states it (same result, no warning)")
    record = Record("predictive_bound", given, seed=seed, seed_from=source)
    shown = [f"{k}={v!r}" for k, v in given.items() if v is not None and k not in ("fit", "survival", "beta") and not (k == "model" and sizes is None)]
    call = f"predictive_bound({', '.join([repr(given['fit']) if sizes else 'fit', 'data', *shown, *(['rng=rng'] if sizes else [])])})"
    return SurvXPredictiveBound(settings=record, _record=record, model_call=call, split_n=sizes, **out)
