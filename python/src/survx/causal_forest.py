"""causal_forest() and average_effect() (r/R/zzh-forest-rcausal.R): effects of a treatment that differ between subjects. The preliminary regressions are forests of this package; the scores, the effects
and their variances come from the core (sc_rf_*; sources there and in sx_references("causal_forest"))."""
import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, NoEventsError, SurvXError, check
from ._formula import _all_vars, update_formula
from ._lib import lib
from ._plot._figure import figure
from ._references import TOPICS
from ._result import Result
from ._reval import Env
from ._rlang import Sym, parse_formula
from ._rng import resolve_seed
from ._rvalues import Char, Factor, as_character_num, as_factor, droplevels
from ._settings import Record
from .event import Event
from .nonparametric import _call_text
from .results import NamedMatrix, RList, Table
from .rforest import (FAMILIES, NAN, RULES, SurvXForest, _codes, _Data, _encode, average, count, drop_down, grow, limits, node_values, options, rows_first, share, variance, weighted)

TARGETS = ("rmst", "survival")
WHATS = ("effects", "groups", "covariate", "overlap", "importance")


class SurvXCausalForest(Result):
    """The result of :func:`causal_forest`. Attributes: ``tau`` and ``variance`` (out-of-bag effects of the rows and their variances), ``e`` (probability of treatment), ``m`` (mean outcome),
    ``W`` (treatment, 0 or 1), ``num`` and ``den`` (parts of the doubly robust score), ``treatment``, ``levels``, ``survival`` (horizon and target, or None), ``outcome``, ``cluster``,
    ``forest`` (the forest of effects), ``settings`` and ``model_call``."""
    _r_class = "SurvXCausalForest"
    _slots = ("settings", "model_call", "forest", "treatment", "levels", "W", "e", "m", "num", "den", "tau", "variance", "survival", "outcome", "cluster", "_call", "_data")
    _WHY = {"coef": "it has no parameters; see average_effect() and predict()", "vcov": "it has no parameters; predict(se_fit=True) gives standard errors",
            "confint": "use average_effect() or predict(se_fit=True)", "logLik": "it has no likelihood", "residuals": "the effect of a single row is not observed",
            "simulate": "it does not specify a distribution to draw from; use sim_surv() for simulated data"}

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for a causal forest: {self._WHY.get(generic, 'it has no likelihood')}"

    def _method_keys(self):
        return [k for k in TOPICS["causal_forest"] if self.survival is not None or k != "cui2023"]

    def __getstate__(self):                                         # the data of the user stay with the user
        return {**self.__dict__, "_data": None}

    def nobs(self):
        """The number of rows."""
        return len(self.tau)

    def formula(self):
        """The formula."""
        return self._call[1]

    def model_matrix(self):
        """The covariates as numbers; factors as the codes 0, 1, ... of their levels."""
        return self.forest.model_matrix()

    def update(self, formula=None, data=None, **changes):
        """The forest grown again with changes: a formula in which ``.`` stands for the old side, other data, or any argument of causal_forest()."""
        fn, old, args = self._call
        data = self._data if data is None else data
        if data is None:
            raise InvalidInputError("update(): a copied or stored fit does not hold its data; give data")
        return fn(old if formula is None else update_formula(old, formula), data, **{**args, **changes})

    def _word(self):
        s = self.survival
        what = f"mean {self.outcome}" if s is None else ("restricted mean survival time to " if s["target"] == "rmst" else "probability of surviving beyond ") + fmt.format_real([s["horizon"]])[0]
        return f"{what}, {self.treatment} = {self.levels[1]} minus {self.levels[0]}"

    def _lines(self):
        a, num = average_effect(self), lambda v: _render.num(v, 4)[0]
        q = [num(v) for v in _core.quantile(self.tau, [0.1, 0.5, 0.9])]
        cui = "" if self.survival is None else "; Cui et al. (2023)"
        return ["Causal forest" if self.survival is None else "Causal survival forest", "", f"Effect: {self._word()}",
                f"Rows: {len(self.tau)} ({np.count_nonzero(self.W == 0)} {self.levels[0]}, {np.count_nonzero(self.W == 1)} {self.levels[1]}), trees: {self.forest.ntree}", "",
                f"Average effect: {num(a['estimate'])} (se {num(a['se'])}, 95% interval {num(a['lower'])} to {num(a['upper'])})",
                f"Out-of-bag effects of the rows: 10% {q[0]}, median {q[1]}, 90% {q[2]}", 'See plot("groups") before reading differences between rows as real.', "",
                f"Methods: Athey, Tibshirani & Wager (2019){cui}. See sx_references()."]

    def __repr__(self):
        return "\n".join(self._lines())

    def summary(self):
        """The print and the split importance of the covariates, as text that is printed."""
        from .forest_tools import importance
        from .scan import ScanSummary
        i = importance(self)
        o = np.argsort(-i["importance"], kind="stable")[:10]
        return ScanSummary("\n".join([*self._lines(), "", "Split importance:",
                                      fmt.print_frame(["variable", "importance"], [i["variable"][o], np.array(_render.num(i["importance"][o], 4), dtype=object)], [""] * len(o))]))

    def to_frame(self):
        """The out-of-bag effect of every row with its standard error and limits, the probability of treatment and the treatment, as a pandas data frame."""
        p = self.predict(se_fit=True)
        return Table({"effect": p["fit"], "se": p["se"], "lower": p["lower"], "upper": p["upper"], "propensity": self.e,
                      "treatment": np.array(self.levels, dtype=object)[self.W.astype(int)]}).to_frame()

    @public()
    def predict(self, newdata=None, se_fit=False, level=0.95):
        """The effect of the treatment for every row.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            None: out-of-bag effects of the training rows.
        se_fit : bool
            Also standard errors and limits, by the little bags (with ``bags=1`` by the infinitesimal jackknife).
        level : float
            Level of the limits.

        Returns
        -------
        numpy.ndarray, or RList with fit, se, lower and upper
        """
        f = self.forest
        fit, var = self.tau, self.variance
        if newdata is not None:
            X = f._new_x(newdata)
            if np.isnan(X).any():
                raise InvalidInputError("newdata has missing covariate values")
            leaf = drop_down(f.trees, f.ntree, X, f.xtype, f.settings["threads"])
            fit, tree = weighted(f, 2 if self.survival is None else 4, leaf, len(X), tree=se_fit)
            fit = fit[:, 0]
            var = variance(f, tree, len(X)) if se_fit else None
        return RList({"fit": fit, **dict(zip(("se", "lower", "upper"), limits(fit, var, level)))}) if se_fit else fit

    @figure(what=WHATS)
    def plot(self, d, what="effects", variable=None, groups=4, level=0.95, hide=None):
        """The figures of a causal forest.

        Parameters
        ----------
        what : {"effects", "groups", "covariate", "overlap", "importance"}
            The effect of every row in increasing order; doubly robust averages in groups of the estimated effect; the effects against a covariate; the probabilities of treatment by the treatment
            received; the split importance.
        variable : str or None
            "covariate": the covariate; None: the one with the largest importance.
        groups : int
            "groups": number of groups.
        level : float
            Level of the intervals.
        hide : str or list of str, or None
            Optional parts that are left out, such as "band", "interval", "average", "forest", "reference", "stem" or "legend".

        Returns
        -------
        FigureResult
        """
        from ._plot._causal import causal_figure
        from ._plot._forests import draw
        return draw(d, causal_figure(self, what, variable, count(groups, "groups", 2), level), hide)


def _treatment(data, name):
    """The treatment as 0/1 numbers and its two values."""
    try:
        a = Env(data).get(name) if isinstance(name, str) else None
    except SurvXError:
        a = None
    if a is None:
        raise InvalidInputError('treatment: the name of a column of data, for example treatment="arm"')
    if isinstance(a, Factor):
        a = droplevels(Factor(a.codes, ["0", "1"]) if a.logical else a)
    elif isinstance(a, Char):
        a = as_factor(a)
    elif isinstance(a, np.ndarray) and a.ndim == 1:
        u = np.unique(a[~np.isnan(a)])
        a = Factor(np.where(np.isnan(a), -1, np.searchsorted(u, a)), [as_character_num(float(v)) for v in u])
    if len(a.levels) != 2:
        raise InvalidInputError("the treatment must have exactly two values")
    if (a.codes < 0).any():
        raise InvalidInputError("the treatment has missing values")
    return a.codes.astype(np.float64), list(a.levels)


@public(target=TARGETS)
def causal_forest(formula, data, treatment, horizon=None, target="rmst", ntree=2000, mtry=None, nodesize=5, sample_fraction=0.5, honesty=True, bags=20, propensity=None, cluster=None,
                  nuisance_trees=500, threads=1, rng=None):
    """Causal forests: effects of a treatment that differ between subjects.

    Estimates the effect of a two-valued treatment given the covariates with a causal forest (Athey, Tibshirani and Wager 2019). With a numeric or 0/1 response the effect is a difference of means; with
    ``Event(time, status)`` a causal survival forest (Cui et al. 2023) estimates the difference of the restricted mean survival time, or of the survival probability, at `horizon`. Outcome and
    treatment are first regressed on the covariates (out of bag), which makes the estimate insensitive to small errors of these regressions.

    Use it when you ask for whom a treatment works. The causal reading needs that the covariates hold every confounder, that every subject could have received either treatment, and no interference
    between subjects. For one average effect with a model of your choice see :func:`adjusted_risk`.

    Parameters
    ----------
    formula : str
        ``"response ~ covariates"``, without the treatment.
    data : pandas or polars data frame, or dict of columns
        The data, without missing values.
    treatment : str
        The column of the treatment: 0/1, bool, or two values (the first is the control).
    horizon, target : float or None, {"rmst", "survival"}
        For ``Event()`` responses: the time, and the restricted mean survival time up to it or the probability of surviving beyond it.
    ntree, nuisance_trees : int
        Trees of the causal forest and of the preliminary regressions.
    mtry, nodesize, sample_fraction, honesty, bags
        As in :func:`rforest`; the little bags give the variance. Each daughter of a split keeps at least `nodesize` rows of each treatment group (Wager and Athey 2018); `honesty` refers to this
        forest, the preliminary regressions are always honest. mtry None: the square root of the number of covariates plus 20.
    propensity : float, array-like or None
        Known probabilities of treatment (randomised trial): one number, or one per row.
    cluster : array-like or None
        Cluster of every row.
    threads : int
        Number of threads, at most 1024; the results do not depend on it.
    rng : int or numpy.random.Generator
        Required. A whole number gives the forest of R with ``rng = "core"`` and that seed.

    Returns
    -------
    SurvXCausalForest
        With ``predict()``, ``plot(what)``, ``summary()``, ``to_frame()`` and ``update()``; :func:`average_effect` and :func:`importance` work on it.

    Notes
    -----
    An effect of 2 means that the outcome of a subject with these covariates is higher by 2 units with the second value of the treatment than with the first. The effect of one subject is never
    observed: the numbers are averages over similar subjects, their limits are wide, and a ranking of subjects should be checked in groups, ``plot("groups")``. Overlap is checked with
    ``plot("overlap")``: the probabilities of treatment must stay away from 0 and 1. For censored times, censoring must be independent given covariates and treatment. Delayed entry and competing
    events are refused.

    References
    ----------
    Athey S, Tibshirani J, Wager S (2019) Generalized random forests. Annals of Statistics 47:1148-1178. Cui Y, Kosorok MR, Sverdrup E, Wager S, Zhu R (2023) Estimating heterogeneous treatment effects
    with right-censored data via causal survival forests. Journal of the Royal Statistical Society, Series B 85:179-211.

    All references: ``sx_references("causal_forest")``.

    See Also
    --------
    average_effect, rforest, adjusted_risk

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x": r.uniform(size=300), "a": r.binomial(1, 0.5, 300)}
    >>> data["y"] = 2 * data["a"] * data["x"] + r.normal(size=300)
    >>> survx.causal_forest("y ~ x", data, "a", ntree=200, nuisance_trees=100, rng=1).tau.shape
    (300,)
    """
    given = dict(treatment=treatment, horizon=horizon, target=target, ntree=ntree, mtry=mtry, nodesize=nodesize, sample_fraction=sample_fraction, honesty=honesty, bags=bags, propensity=propensity,
                 cluster=cluster, nuisance_trees=nuisance_trees, threads=threads)
    seed = resolve_seed(rng)
    W, levels = _treatment(data, treatment)
    right = parse_formula(formula).args[-1]
    if treatment in _all_vars(right) and right != Sym("."):
        raise InvalidInputError("the treatment must not be among the covariates")
    d = _Data(formula, data, leave=(treatment,))
    if d.unsupervised or d.multi:
        raise InvalidInputError("causal_forest() needs one response: a number or Event(time, status)")
    y, surv = d.y, isinstance(d.y, Event)
    X, xtype, xlevels = _encode(d.mf, d.labels)
    lost = np.isnan(X).any(axis=0)
    if lost.any():
        raise InvalidInputError(f"missing values in {', '.join(k for k, m in zip(d.labels, lost) if m)}; remove those rows")
    if surv:
        v = y.values
        if np.isnan(v).any():
            raise InvalidInputError("the response has missing values")
        if v.shape[1] > 2:
            raise InvalidInputError("causal_forest() does not support delayed entry: the doubly robust score of Cui et al. (2023) is for right censoring")
        time, status = rows_first(v[:, 0]), v[:, 1].astype(np.int32)
        if status.max() > 1:
            raise InvalidInputError('causal_forest() takes one event type; for competing risks see adjusted_risk(method="aiptw") with csc() or fg()')
        h = None if horizon is None else _numbers(horizon)
        if not h or len(h) != 1 or not 0 < h[0] < float("inf"):
            raise InvalidInputError("horizon: the time up to which the effect is measured")
        horizon = h[0]
        if not ((status == 1) & (time <= horizon)).any():
            raise NoEventsError("no event before the horizon")
        if horizon > time.max():
            raise InvalidInputError("horizon is beyond the follow-up")
        Y = time
    else:
        if horizon is not None:
            raise InvalidInputError("horizon is for Event() responses")
        y = as_factor(y) if isinstance(y, Char) else y
        if isinstance(y, Factor) and len(y.levels) == 2:
            y = np.where(y.codes < 0, NAN, y.codes)
        if not isinstance(y, np.ndarray) or y.ndim != 1 or not np.isfinite(y).all():
            raise InvalidInputError("the response must be numeric or 0/1 without missing values")
        Y = rows_first(y)
    n, p = X.shape
    if n < 50:
        raise InvalidInputError("a causal forest needs at least 50 rows")
    cluster = _codes(cluster, n, "cluster")
    ntree, bags, trees0, threads = count(ntree, "ntree", 50), count(bags, "bags"), count(nuisance_trees, "nuisance_trees", 50), count(threads, "threads")
    if ntree % bags:
        raise InvalidInputError("ntree must be a multiple of bags")
    if mtry is None:
        mtry = min(int(_ew.ew(_ew.CEILING, _ew.ew(_ew.ADD, _ew.ew(_ew.SQRT, float(p)), 20.0))), p)
    mtry = count(mtry, "mtry")
    if mtry > p:
        raise InvalidInputError(f"mtry cannot exceed the number of covariates ({p})")
    nodesize, sample_fraction = count(nodesize, "nodesize"), share(sample_fraction, "sample_fraction")
    base = dict(ntree=trees0, mtry=mtry, nodesize=5, minevent=0, nodedepth=-1, nsplit=0, splitmethod="axis", oblique=0, sample="subsample", sample_fraction=0.5, honesty=True, honesty_fraction=0.5,
                bags=1, alpha=0.05, minprop=0.1, threads=threads, seed=seed, rng="core", variance="infjack", na_action="refuse", probs=None, cause_weights=None, class_rule="highest")

    def make(X, xtype, Y, family, code, rule, s, stream, moment=0):
        ytype = np.zeros(Y.shape[1], dtype=np.int32)
        trees, inbag = grow(FAMILIES[code], RULES[rule], X, xtype, Y, ytype, s["ntree"], *options(s, 1, moment=moment), None, cluster, None, None, threads, _core.stream(seed, stream))
        return SurvXForest(terms=d.terms, _rhs=d.covariates, family=family, splitrule=rule, X=X, xtype=xtype, xlevels=xlevels, covariates=d.labels, Y=Y, ytype=ytype, ynames=d.names, cluster=cluster, n=len(X), ncause=1,
                           trees=trees, ntree=s["ntree"], inbag=inbag, leaf=drop_down(trees, s["ntree"], X, xtype, threads), settings=s, extra={})

    def regress(v, stream):
        f = make(X, xtype, v.reshape(-1, 1), "regression", "regression", "variance", base, stream)
        return average(f, node_values(f, 6), f.leaf, n, True)[0][:, 0]
    if propensity is None:
        e = regress(W, 1)
    else:
        e = _numbers(propensity)
        if not e or len(e) not in (1, n) or not all(0 < v < 1 for v in e):
            raise (InvalidTypeError if e is None else InvalidInputError)(f"propensity must be probabilities between 0 and 1: one number, or one for each of the {n} rows")
        e = np.resize(np.array(e), n)
    if np.isnan(e).any():
        raise InvalidInputError("some rows are never out of bag; increase nuisance_trees")
    if e.min() <= 0 or e.max() >= 1:
        raise InvalidInputError("estimated probabilities of treatment equal to 0 or 1: the arms do not overlap; restrict the data or give propensity")
    w_res = _ew.ew(_ew.SUB, W, e)
    if not surv:
        m = regress(Y, 2)
        y_res = _ew.ew(_ew.SUB, Y, m)
        num, den, moment = _ew.ew(_ew.MUL, w_res, y_res), _ew.ew(_ew.MUL, w_res, w_res), 1
        fit_Y = np.column_stack([y_res, w_res, W])
    else:                                                          # survival and censoring forests of (covariates, treatment) on the grid of observed times up to the horizon
        grid, code, moment = np.unique(np.r_[0.0, time[time <= horizon]]), TARGETS.index(target), 3
        inner = np.unique(time[time <= horizon])
        grid = np.r_[0.0, inner]
        if len(grid) > 201:
            grid = np.unique(np.r_[0.0, _core.quantile(inner, _ew.ew(_ew.DIV, np.arange(1.0, 201), 200.0), 1)])
        XW, xt, K = np.column_stack([X, W]), np.r_[xtype, 0].astype(np.int32), len(grid)
        s0 = {**base, "nodesize": 15, "nsplit": 10, "mtry": min(p + 1, mtry)}

        def curves(event, stream):
            f = make(XW, xt, np.column_stack([time, event]), "survival", "survival", "logrank", s0, stream)
            v = node_values(f, 1, grid)
            return f, v, lambda leaf: average(f, v, leaf, n, True)[0]

        def q_of(S):
            out = np.empty(n * K)
            check(lib.sc_rf_survival_q(n, K, grid, rows_first(S), horizon, code, out), "random forest")
            return out.reshape(n, K)
        fS, _, S_at = curves(status, 3)

        def arm(w):
            Z = XW.copy()
            Z[:, -1] = w
            return q_of(S_at(drop_down(fS.trees, fS.ntree, Z, xt, threads)))[:, 0]
        q1, q0 = arm(1.0), arm(0.0)
        m = _ew.ew(_ew.ADD, _ew.ew(_ew.MUL, e, q1), _ew.ew(_ew.MUL, _ew.ew(_ew.COMPLEMENT, e), q0))
        Q, SC = q_of(S_at(fS.leaf)), np.ones((n, K))
        if ((status == 0) & (time <= horizon)).any():
            fC, _, C_at = curves(1 - status, 4)
            SC = C_at(fC.leaf)
        num, den = np.empty(n), np.empty(n)
        rc = lib.sc_rf_causal_survival(n, K - 1, grid[1:].copy(), rows_first(SC[:, 1:]), rows_first(Q[:, 1:]), rows_first(Q[:, 0]), W, e, m, time, status, horizon, code, num, den)
        if rc == -2:
            raise SurvXError("the estimated probability of remaining uncensored is 0 before the horizon; choose an earlier horizon")
        check(rc, "causal survival scores")
        fit_Y = np.column_stack([num, den, W])
    s = {**base, "ntree": ntree, "nodesize": nodesize, "sample_fraction": sample_fraction, "honesty": bool(honesty), "bags": bags, "variance": "littlebags" if bags > 1 else "infjack"}
    f = make(X, xtype, fit_Y, "regression", "moment", "variance", s, 5, moment)
    tau, tree = weighted(f, 4 if surv else 2, f.leaf, n, True, tree=True)
    record = Record("causal_forest", {"formula": formula, **given, "rng": None}, removed=0, seed=seed, seed_from="generator" if isinstance(rng, np.random.Generator) else "user")
    defaults = dict(treatment=None, horizon=None, target="rmst", ntree=2000, mtry=None, nodesize=5, sample_fraction=0.5, honesty=True, bags=20, propensity=None, cluster=None, nuisance_trees=500, threads=1)
    return SurvXCausalForest(settings=record, _record=record, model_call=_call_text("causal_forest", formula, given, defaults), _call=(causal_forest, d.formula, {**given, "rng": seed}), _data=data, forest=f,
                             treatment=treatment, levels=levels, W=W, e=e, m=m, num=num, den=den, tau=tau[:, 0], variance=variance(f, tree, n), survival={"horizon": horizon, "target": target} if surv else None,
                             outcome=d.names[0], cluster=cluster)


@public()
def average_effect(object, subset=None, level=0.95):
    """Average treatment effect of a causal forest.

    The augmented inverse probability weighted (doubly robust) average of the effects, with a standard error that respects clusters (Athey and Wager 2019). Each row gives a score: its estimated effect
    plus a correction by its residual, weighted by the inverse of the estimated probability of the treatment it received; the estimate is the mean of the scores.

    Parameters
    ----------
    object : SurvXCausalForest
        A forest of :func:`causal_forest`.
    subset : array-like or None
        A subgroup chosen before looking at the effects: one bool per row, or row numbers (0 is the first); None: every row.
    level : float
        Level of the interval.

    Returns
    -------
    Table
        One row with estimate, se, lower, upper and n.

    Notes
    -----
    ``estimate = 1.2, lower = 0.6, upper = 1.8``: on average over the rows used, the second treatment raises the outcome (or the restricted mean survival time, or the survival probability) by 1.2 units.
    A subgroup chosen after looking at the estimated effects gives limits that are too narrow. Probabilities of treatment near 0 or 1 make the estimate unstable.

    References
    ----------
    Athey S, Wager S (2019) Estimating treatment effects with causal forests: an application. Observational Studies 5:37-51.

    See Also
    --------
    causal_forest

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x": r.uniform(size=300), "a": r.binomial(1, 0.5, 300)}
    >>> data["y"] = 2 * data["a"] * data["x"] + r.normal(size=300)
    >>> fit = survx.causal_forest("y ~ x", data, "a", ntree=200, nuisance_trees=100, rng=1)
    >>> survx.average_effect(fit).names
    ['estimate', 'se', 'lower', 'upper', 'n']
    """
    f = object
    if not isinstance(f, SurvXCausalForest):
        raise InvalidTypeError(f"object must be a causal forest of causal_forest(), not {type(f).__name__}")
    n = len(f.tau)
    keep = np.ones(n, dtype=np.int32)
    if subset is not None:
        try:
            s = np.asarray(subset)
        except ValueError:
            s = np.empty(0)
        if s.ndim == 1 and s.dtype.kind == "b" and len(s) == n:
            keep = s.astype(np.int32)
        elif s.ndim == 1 and s.dtype.kind in "iu" and len(s) and s.min() >= 0 and s.max() < n:
            keep = np.zeros(n, dtype=np.int32)
            keep[s] = 1
        else:
            raise InvalidInputError("subset must be one bool per row, or row numbers")
        if np.count_nonzero(keep) < 2:
            raise InvalidInputError("subset holds fewer than two rows")
    lost = np.isnan(f.tau)
    keep[lost] = 0
    est, se = np.empty(1), np.empty(1)
    check(lib.sc_rf_average_effect(n, np.where(lost, 0.0, f.tau), f.num, f.den, f.e, f.cluster, keep, est, se, None), "average effect")
    s, lower, upper = limits(est, _ew.ew(_ew.MUL, se, se), level)
    return Table({"estimate": est, "se": se, "lower": lower, "upper": upper, "n": np.array([np.count_nonzero(keep)])})
