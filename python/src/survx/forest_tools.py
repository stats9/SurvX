"""importance(), min_depth(), partial_dependence() and proximity() of a forest (r/R/zzh-forest-importance.R). The numbers come from the core (sc_rf_*); the sources are listed there."""
import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check
from ._lib import lib
from ._plot._figure import figure
from ._result import Generics
from ._rng import resolve_seed
from ._settings import Record
from .results import Table
from .rforest import (EVENTS, FAMILIES, NAN, RULES, SurvXForest, average, count, decide, drop_down, fitted_y, grow, limits, main_values, node_values, options, response_names, rows_first,
                      specs, tree_args)

TYPES = ("permute", "random", "anti", "conditional", "split", "holdout")
SES = ("none", "delete_d", "subsample", "bootstrap")
MEASURES = ("default", "brier", "gmean")
OBJ = object                                     # the kind of a column of texts; the functions have an argument of this name


def _forest(object, name):
    if not isinstance(object, SurvXForest):
        raise InvalidTypeError(f"object must be a forest of rforest(), not {type(object).__name__}: {name}() reads its trees")
    return object


def complete_x(f):
    return f.extra.get("imputed", f.X)


def _texts(v):
    return np.array(_render.num(v, 4), dtype=object)


# ---------------------------------------------------------------------------------------------- importance
class SurvXImportance(Table, Generics):
    """The result of :func:`importance`: a table with the columns variable, outcome, importance and, with standard errors, se, lower and upper; ``attrs["info"]`` holds the type."""
    _r_class = "SurvXImportance"

    def _method_keys(self):
        return ["breiman2001", "ishwaran2007", *(["ishwaran_lu2019"] if self.attrs["info"]["se"] != "none" else [])]

    def __repr__(self):
        at = np.lexsort((-np.nan_to_num(self["importance"], nan=-np.inf), self["outcome"].astype(str)))
        cols = [k for k in self.names if k not in ("variable", "outcome")]
        return f"Variable importance ({self.attrs['info']['type']})\n\n" + fmt.print_frame(["variable", "outcome", *cols], [self["variable"][at], self["outcome"][at],
                                                                                           *(_texts(self[k][at]) for k in cols)], [""] * len(at))

    @figure()
    def plot(self, d, hide=None):
        """The importance of every covariate with its interval; hide: optional parts that are left out ("reference", "stem", "interval")."""
        from ._plot._forests import draw, importance_figure
        return draw(d, importance_figure(self), hide)


def _brier_times(f):
    """The times of the integrated Brier score: the event times, or 50 of their quantiles."""
    t = f.time[f.status > 0]
    u = np.unique(t)
    return u if len(u) <= 50 else np.unique(_core.quantile(t, _ew.ew(_ew.DIV, np.arange(1.0, 51), 51.0), 1))


def _target(f, measure, times):
    """What the error is computed from: terminal values, responses and error measures. With "brier" of an Event() forest the integrated Brier score with inverse probability of censoring
    weights (Graf et al. 1999; Gerds and Schumacher 2006)."""
    if measure != "brier" or f.family not in EVENTS:
        v = main_values(f)
        if f.family == "classification" and measure != "brier":
            v.value = decide(f, v.value)
        return v, fitted_y(f), specs(f, measure)
    n, nt, surv, K = f.n, len(times), f.family == "survival", f.ncause
    W, own = np.empty(n * nt), np.empty(n)
    rc = lib.sc_ipcw_weights(n, f.time, f.status, 0, 0, None, None, nt, times, W, own, None)
    if rc == -7:
        raise SurvXError('measure="brier": no subject is followed beyond the last time, so its weight is infinite')
    check(rc, "inverse probability of censoring weights")
    Y, out = [], np.empty(2 * n * nt)
    for k in range(1, K + 1):
        check(lib.sc_rf_brier_data(n, f.time, f.status, k, nt, times, W, int(surv), out), "random forest")
        Y.append(out.reshape(n, 2 * nt).copy())
    codes = [((5, k * nt, 2 * k * nt, nt, k + 1), "integrated Brier score" + ("" if surv else f", cause {k + 1}")) for k in range(K)]
    return node_values(f, 1 if surv else 2, times), np.column_stack(Y), codes


def _once(f, type, target, group, ngroup, cond, ensemble, seed):
    """One call of the core: groups x error measures."""
    (v, Y, own), X = target, complete_x(f)
    ns = 1 if type == "split" else len(own)
    out = np.empty(ngroup * ns)
    check(lib.sc_rf_vimp(*tree_args(f), f.n, X.shape[1], rows_first(X), f.xtype, Y.shape[1], rows_first(Y), f.inbag, v.d, v.value, len(own), np.array([k for k, _ in own], dtype=np.int32).reshape(-1),
                         TYPES.index(type), ngroup, group, cond, int(ensemble), seed, f.settings["threads"], out), "random forest")
    return out.reshape(ngroup, ns)


def _grow_again(f, X, xtype, Y, settings, id, cluster, weights, seed):
    """Trees by the rule of the forest on other data."""
    kind = "moment" if f.splitrule == "quantile" else {"pseudo": "multivariate" if len(f.ytype) > 1 else "regression", "ordinal": "regression"}.get(f.family, f.family)
    trees, inbag = grow(FAMILIES[kind], RULES[f.splitrule], X, xtype, Y, f.ytype, f.ntree, *options(settings, f.ncause, settings["probs"]), id, cluster, weights, settings["cause_weights"],
                        settings["threads"], seed)
    extra = {k: v for k, v in f.extra.items() if k != "imputed"}
    return f._with(X=X, xtype=xtype, trees=trees, inbag=inbag, leaf=drop_down(trees, f.ntree, X, xtype, settings["threads"]), extra=extra)


def _holdout(f, target, group, ngroup):
    """The error of a forest grown without the covariates minus that of the forest (Lu and Ishwaran 2018)."""
    X, (v, Y, own) = complete_x(f), target(f)
    out, full = np.empty((ngroup, len(own))), rows_first(average(f, v, f.leaf, f.n, True)[0])
    for g in range(ngroup):
        keep = group != g
        if not keep.any():
            raise InvalidInputError("holdout: a group holds every covariate")
        k = int(np.count_nonzero(keep))
        s = {**f.settings, "mtry": min(f.settings["mtry"], k), "oblique": min(f.settings["oblique"], max(2, k))}
        h = _grow_again(f, rows_first(X[:, keep]), f.xtype[keep], fitted_y(f), s, f.id, f.cluster, f.weights, s["seed"])
        w = rows_first(average(h, target(h)[0], h.leaf, h.n, True)[0])
        for j, (code, _) in enumerate(own):
            e = np.empty(1)
            check(lib.sc_rf_holdout(f.n, w.shape[1], w, full.shape[1], full, Y.shape[1], rows_first(Y), *code, e), "random forest")
            out[g, j] = e[0]
    return out


def _groups_of(f, groups, type):
    names = f.covariates
    if groups is None:
        return np.arange(len(names), dtype=np.int32), names
    if not isinstance(groups, dict) or not groups or not all(isinstance(k, str) and k for k in groups):
        raise InvalidInputError("groups must be a dict: name of the group -> its covariates")
    if type == "split":
        raise InvalidInputError('groups are not used with type="split"')
    own = {k: [v] if isinstance(v, str) else list(v) for k, v in groups.items()}
    every = [v for k in own.values() for v in k]
    wrong = [str(v) for v in every if v not in names]
    if wrong:
        raise InvalidInputError(f"not covariates of the forest: {', '.join(dict.fromkeys(wrong))}")
    if len(set(every)) < len(every):
        raise InvalidInputError("a covariate can be in one group only")
    code = np.full(len(names), -1, dtype=np.int32)
    for g, v in enumerate(own.values()):
        code[[names.index(k) for k in v]] = g
    return code, list(own)


def _condition_of(f, condition, type):
    if type != "conditional":
        if condition is not None:
            raise InvalidInputError('condition is used with type="conditional"')
        return None
    names, p = f.covariates, len(f.covariates)
    cond = np.ones((p, p), dtype=np.int32)
    if condition is not None:
        own = {k: [v] if isinstance(v, str) else list(v) for k, v in condition.items()} if isinstance(condition, dict) else None
        if own is None or any(k not in names for k in own) or any(k not in names for v in own.values() for k in v):
            raise InvalidInputError("condition must be a dict: covariate -> the covariates that condition it")
        for k, v in own.items():
            cond[names.index(k)] = [int(a in v) for a in names]
    cond[np.arange(p), np.arange(p)] = 0
    return cond.reshape(-1)


@public(type=TYPES, se=SES, measure=MEASURES)
def importance(object, type=None, se="none", B=100, groups=None, measure="default", condition=None, ensemble=True, level=0.95, rng=None):
    """Variable importance of a random forest.

    The increase of the out-of-bag error when a covariate is disturbed. A value near zero or negative means that the covariate does not help prediction; values are on the scale of the error
    measure. It does not give the direction of an effect (:func:`partial_dependence`) and is not a test.

    Parameters
    ----------
    object : SurvXForest or SurvXCausalForest
        A forest of :func:`rforest` or :func:`causal_forest`; the latter has the split importance only.
    type : {"permute", "random", "anti", "conditional", "split", "holdout"} or None
        None: "permute", and "split" for a causal forest. "permute" (Breiman 2001): the values are permuted; "random" and "anti" (Ishwaran 2007): at splits of the covariate a case goes to a random or to the opposite daughter; "conditional"
        (Strobl et al. 2008): permutation within cells of the other covariates; "split": the sum of the split statistics; "holdout" (Lu and Ishwaran 2018): error of a forest grown without the
        covariate minus that of the forest.
    se : {"none", "delete_d", "subsample", "bootstrap"}
        The delete-d jackknife, the subsampling estimator, or the .164 bootstrap (Ishwaran and Lu 2019). Each grows `B` further forests, the first two on subsamples of ``n ** 0.75`` rows.
    B : int
        Number of further forests of `se`, at least 10.
    groups : dict or None
        Name of a group -> its covariates, which are disturbed together.
    measure : {"default", "brier", "gmean"}
        "default": one minus Harrell's C (survival, competing risks), the mean squared error (numbers), the misclassification (classes) or, with ``class_rule="rfq"`` or balanced sampling, one
        minus the geometric mean of the class rates. "brier": the Brier score; for survival and competing risks the integrated Brier score over the event times (at most 50), which measures the
        predicted probabilities and not only their order. "gmean": one minus the geometric mean of the class rates.
    condition : dict or None
        For "conditional": covariate -> the covariates that condition it; None: all others.
    ensemble : bool
        True: the error of the disturbed ensemble; False: the mean over the trees (Breiman-Cutler).
    level : float
        Level of the intervals.
    rng : int, numpy.random.Generator or None
        The permutations; None: the number of the forest.

    Returns
    -------
    SurvXImportance
        A table with variable, outcome, importance and, with `se`, se, lower and upper; it has a ``plot()`` method.

    Notes
    -----
    ``importance = 0.05`` with the default error of a survival forest means that disturbing the covariate raises one minus Harrell's C by 0.05. With correlated covariates each one can replace the
    others, so all of them can look unimportant: disturb them together with `groups`. An interval that holds 0 does not show that the covariate has no effect.

    References
    ----------
    Breiman L (2001) Random forests. Machine Learning 45:5-32. Ishwaran H, Lu M (2019) Standard errors and confidence intervals for variable importance in random forest regression, classification,
    and survival. Statistics in Medicine 38:558-582.

    All references: ``sx_references("rforest")``.

    See Also
    --------
    rforest, min_depth, partial_dependence

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x1": r.normal(size=200), "x2": r.normal(size=200)}
    >>> data["y"] = data["x1"] + r.normal(size=200)
    >>> v = survx.importance(survx.rforest("y ~ x1 + x2", data, ntree=100, rng=1))
    >>> bool(v["importance"][0] > v["importance"][1])
    True
    """
    from .causal_forest import SurvXCausalForest
    if isinstance(object, SurvXCausalForest):
        return _causal(object, type, se, groups, measure, condition)
    f, type = _forest(object, "importance"), type or "permute"
    if f.family == "unsupervised":
        raise InvalidInputError("an unsupervised forest has no response, so no error to increase; use proximity()")
    if f.settings["sample"] == "none":
        raise InvalidInputError('importance needs out-of-bag rows: grow the forest with sample="subsample" or "bootstrap"')
    if f.id is not None and type == "holdout":
        raise InvalidInputError("holdout importance is not available with id")
    if se != "none":
        if type in ("split", "holdout"):
            raise InvalidInputError(f'se is not available for type="{type}"')
        if f.id is not None or f.cluster is not None or f.family == "ordinal":
            raise InvalidInputError("standard errors of the importance are not available with id, cluster or an ordinal response")
        B = count(B, "B", 10)
    group, names = _groups_of(f, groups, type)
    cond, ngroup = _condition_of(f, condition, type), len(names)
    if measure == "gmean" and not (f.ytype >= 2).any():
        raise InvalidInputError('measure="gmean" is for classes')
    times = _brier_times(f) if measure == "brier" and f.family in EVENTS else None
    target = lambda f: _target(f, measure, times)
    seed, came = (f.settings["seed"], "forest") if rng is None else (resolve_seed(rng), "generator" if isinstance(rng, np.random.Generator) else "user")
    one = lambda f, seed: _holdout(f, target, group, ngroup) if type == "holdout" else _once(f, type, target(f), group, ngroup, cond, ensemble, seed)
    full = one(f, seed)
    labels = ["split statistic"] if type == "split" else [k for _, k in target(f)[2]]
    out = {"variable": np.array(names * len(labels), dtype=OBJ), "outcome": np.repeat(np.array(labels, dtype=OBJ), ngroup), "importance": full.T.reshape(-1).copy()}
    if se != "none":
        n, X = f.n, complete_x(f)
        b = n if se == "bootstrap" else int(_ew.ew(_ew.CEILING, _ew.ew(_ew.POW, float(n), 0.75)))      # Ishwaran & Lu (2019), sec. 4.3
        sub, fold = np.empty((B, *full.shape)), np.empty(n, dtype=np.int32)
        for k in range(B):
            own = _core.stream(f.settings["seed"], k + 1)
            if se == "bootstrap":
                rows = _core.resample(n, 1, own)[0]
            else:
                check(lib.sc_stratified_folds(n, np.zeros(n, dtype=np.int32), n, own, fold), "folds")
                rows = np.flatnonzero(fold <= b)
            part = {} if f.time is None else {"time": f.time[rows], "status": f.status[rows]}
            if part:
                u, m = np.unique(part["time"], return_counts=True)
                part |= {"utimes": u, "ucount": m.astype(np.float64)}
            h = _grow_again(f._with(Y=f.Y[rows], n=len(rows), **part), rows_first(X[rows]), f.xtype, f.Y[rows], f.settings, None, None, None if f.weights is None else f.weights[rows], own)
            sub[k] = one(h, own)
        var = np.empty(full.shape)
        for j in range(full.shape[1]):
            v = np.empty(ngroup)
            check(lib.sc_rf_vimp_variance(B, ngroup, rows_first(sub[:, :, j]), rows_first(full[:, j]), n, b, int(se == "delete_d"), v), "random forest")
            var[:, j] = v
        out |= dict(zip(("se", "lower", "upper"), limits(out["importance"], var.T.reshape(-1).copy(), level)))
    args = dict(type=type, se=se, level=float(level), ensemble=bool(ensemble))
    return SurvXImportance(out, {"info": {**args, "family": f.family}}, Record("importance", {**args, "rng": None}, seed=seed, seed_from=came))


def _causal(x, type, se, groups, measure, condition):
    """The split statistics of a causal forest."""
    if type not in (None, "split"):
        raise InvalidInputError('a causal forest has no observed effect to compare with, so only the split importance (type="split") is defined')
    if se != "none":
        raise InvalidInputError("standard errors are not available for the split importance")
    for name, v in (("groups", groups), ("condition", condition), ("measure", None if measure == "default" else measure)):
        if v is not None:
            raise InvalidInputError(f"{name} is not used with the split importance of a causal forest")
    f, p = x.forest, x.forest.X.shape[1]
    v, out = node_values(f, 6), np.empty(p)
    check(lib.sc_rf_vimp(*tree_args(f), f.n, p, rows_first(f.X), f.xtype, f.Y.shape[1], rows_first(f.Y), f.inbag, v.d, v.value, 1, np.zeros(5, dtype=np.int32), TYPES.index("split"), p,
                         np.arange(p, dtype=np.int32), None, 1, f.settings["seed"], 1, out), "random forest")
    return SurvXImportance({"variable": np.array(f.covariates, dtype=OBJ), "outcome": np.array(["split statistic"] * p, dtype=OBJ), "importance": out},
                           {"info": dict(type="split", se="none", level=0.95, ensemble=False, family="causal")}, Record("importance", {"type": "split", "rng": None}, seed=f.settings["seed"], seed_from="forest"))


# ---------------------------------------------------------------------------------------------- minimal depth
class SurvXDepth(Table, Generics):
    """The result of :func:`min_depth`: a table with variable, depth and selected; the threshold is in ``attrs["threshold"]``."""
    _r_class = "SurvXDepth"

    def _method_keys(self):
        return ["ishwaran2010"]

    def __repr__(self):
        at = np.argsort(self["depth"], kind="stable")
        return f"Minimal depth (threshold {_render.num(self.attrs['threshold'], 2)[0]})\n\n" + fmt.print_frame(self.names, [
            self["variable"][at], np.array(_render.num(self["depth"][at], 2), dtype=object), np.array(["TRUE" if v else "FALSE" for v in self["selected"][at]], dtype=object)], [""] * len(at))

    @figure()
    def plot(self, d, hide=None):
        """The mean depth of every covariate and the threshold; hide: optional parts that are left out ("threshold", "stem", "legend")."""
        from ._plot._forests import depth_figure, draw
        return draw(d, depth_figure(self), hide)


@public()
def min_depth(object):
    """Minimal depth of the covariates of a forest.

    The depth, averaged over the trees, at which a covariate splits a node for the first time (Ishwaran et al. 2010). Covariates that split close to the root (small depth) matter; those below the
    threshold are selected. It is a second view of the importance that does not depend on an error measure.

    Parameters
    ----------
    object : SurvXForest
        A forest of :func:`rforest`.

    Returns
    -------
    SurvXDepth
        A table with variable, depth and selected; the threshold is in ``attrs["threshold"]``. It has a ``plot()`` method.

    Notes
    -----
    Depth 0 is the root. A covariate above the threshold (the mean depth expected for a covariate without effect) is not selected. The threshold is a rule of thumb and not a test at a stated error
    rate.

    References
    ----------
    Ishwaran H, Kogalur UB, Gorodeski EZ, Minn AJ, Lauer MS (2010) High-dimensional variable selection for survival data. Journal of the American Statistical Association 105:205-217.

    See Also
    --------
    rforest, importance

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x1": r.normal(size=200), "x2": r.normal(size=200)}
    >>> data["y"] = data["x1"] + r.normal(size=200)
    >>> survx.min_depth(survx.rforest("y ~ x1 + x2", data, ntree=100, rng=1)).names
    ['variable', 'depth', 'selected']
    """
    f = _forest(object, "min_depth")
    p = f.X.shape[1]
    depth, threshold = np.empty(p), np.empty(1)
    check(lib.sc_rf_min_depth(*tree_args(f), p, depth, threshold), "random forest")
    return SurvXDepth({"variable": np.array(f.covariates, dtype=OBJ), "depth": depth, "selected": depth <= threshold[0]}, {"threshold": float(threshold[0])})


# ---------------------------------------------------------------------------------------------- partial dependence
class SurvXPartial(Generics):
    """The result of :func:`partial_dependence`. Attributes: ``variable``, ``x`` (grid; levels of a factor), ``y`` (grid of a second covariate), ``outcomes``, ``times``, ``cause``, ``average``
    (grid x outcomes), ``ice`` (outcomes x rows x grid, or None), ``surface`` (x x y x outcomes, or None), ``observed``, ``observed2``, ``factor``, ``factor2`` and ``ylab``."""
    _r_class = "SurvXPartial"
    average = ice = surface = y = observed2 = None
    factor2 = False

    def __init__(self, **values):
        self.__dict__.update(values)

    def _method_keys(self):
        return ["friedman2001", *(["goldstein2015"] if self.ice is not None else [])]

    def _table(self):
        x, y, k = self.x, self.y, len(self.outcomes)
        out = np.array(self.outcomes, dtype=object)
        if self.surface is not None:
            return Table({self.variable[0]: np.tile(x, len(y) * k), self.variable[1]: np.tile(np.repeat(y, len(x)), k), "outcome": np.repeat(out, len(x) * len(y)),
                          "value": self.surface.transpose(2, 1, 0).reshape(-1)})
        return Table({self.variable[0]: np.tile(x, k), "outcome": np.repeat(out, len(x)), "value": self.average.T.reshape(-1)})

    def to_frame(self):
        """The averages as a pandas data frame: one row per grid point and outcome."""
        return self._table().to_frame()

    def __repr__(self):
        t = self._table()
        head = f"Partial dependence of the {self.ylab} on {' and '.join(self.variable)}" + (f" (time {', '.join(self.outcomes)})" if self.times is not None else "")
        return "\n".join([head, fmt.print_frame(t.names, [t[k][:12] for k in t.names], [""] * min(12, len(t))), "Use plot() for the figure."])

    @figure()
    def plot(self, d, hide=None):
        """The averages over the covariate, or a heat map of two covariates; hide: optional parts that are left out ("ice", "rug", "legend")."""
        from ._plot._forests import draw, partial_figure
        return draw(d, partial_figure(self), hide)


def median_time(f):
    return float(_ew.ew(_ew.SIGNIF, float(_core.quantile(f.time[f.status > 0], [0.5])[0]), 3))


def _shown(f, type, times, cause):
    """What is averaged: one column per time, or per response column."""
    if f.family in EVENTS:
        t = [median_time(f)] if times is None else _numbers(times)
        if not t or not np.isfinite(t).all() or min(t) < 0:
            raise InvalidInputError("times must be finite, non-negative numbers")
        t = np.unique(t)
        if f.family == "survival":
            if cause is not None and cause != 1:
                raise InvalidInputError("the forest has one event type")
            v, ylab = node_values(f, 0 if type == "chf" else 1, t), {"chf": "cumulative hazard", "risk": "risk of the event", "survival": "survival probability"}[type]
        else:
            cause = 1 if cause is None else count(cause, "cause")
            if cause > f.ncause:
                raise InvalidInputError(f"cause must be between 1 and {f.ncause}")
            v, ylab = node_values(f, 2, t).columns((cause - 1) * len(t) + np.arange(len(t))), f"cumulative incidence of cause {cause}"
        return v, fmt.format_real(t, trim=True), t, cause, ylab, f.family == "survival" and type == "risk"
    names = f.ylevels[0] if f.family == "classification" else response_names(f) if f.family == "multivariate" else f.ynames
    ylab = {"classification": "class probability", "ordinal": "score of the ordered classes", "pseudo": "pseudo-value of the cumulative incidence"}.get(f.family, f.ynames[0])
    return node_values(f, 6), names, None, None, ylab, False


def _grid(f, j, ngrid):
    """The levels of a factor, else quantiles of the observed values: the positions and their labels."""
    x, known = f.X[:, j], f.xlevels.get(f.covariates[j])
    if known is not None:
        return np.arange(len(known["levels"]), dtype=np.float64), np.array(known["levels"], dtype=object)
    x = x[~np.isnan(x)]
    u = np.unique(x)
    g = u if len(u) <= ngrid else np.unique(_core.quantile(x, _core.seq(0.02, 0.98, ngrid), 1))
    return g, g


def _partial(f, v, X, j, grid, ice):
    (n, p), g, d = X.shape, len(grid), v.d
    out, each = np.empty(g * d), np.empty(g * n * d) if ice else None
    check(lib.sc_rf_partial(*tree_args(f), n, p, rows_first(X), f.xtype, d, v.value, j, g, rows_first(grid), f.settings["threads"], out, each), "random forest")
    return out.reshape(g, d), None if each is None else each.reshape(g, n, d).transpose(2, 1, 0)


@public(type=("survival", "risk", "chf"))
def partial_dependence(object, variable, times=None, cause=None, type="survival", ngrid=25, ice=False, max_ice=200):
    """Partial dependence and individual conditional expectation of a forest.

    The prediction of the forest averaged over the rows while one covariate (or two) is set to the values of a grid (Friedman 2001); with ``ice=True`` also the curve of every row (Goldstein et al.
    2015). Where the individual curves are not parallel, the covariate interacts with others.

    Parameters
    ----------
    object : SurvXForest
        A forest of :func:`rforest`.
    variable : str or list of str
        One or two covariates.
    times : array-like or None
        Horizons of a survival or competing-risks forest; None: the median event time.
    cause : int or None
        The cause of a competing-risks forest; None: 1.
    type : {"survival", "risk", "chf"}
        Survival forests: survival probability, risk of the event or cumulative hazard.
    ngrid : int
        Grid points of a numeric covariate.
    ice : bool
        Keep the curves of the rows (one covariate).
    max_ice : int
        Largest number of rows used for them.

    Returns
    -------
    SurvXPartial
        With ``plot()`` and ``to_frame()``.

    Notes
    -----
    A value of 0.30 of a risk curve at ``x = 2`` is the average predicted risk if every subject of the data had the value 2 and kept the other covariates. It describes the fitted forest, not what
    would happen if the covariate were changed. With strongly correlated covariates some grid points describe rows that do not occur.

    References
    ----------
    Friedman JH (2001) Greedy function approximation: a gradient boosting machine. Annals of Statistics 29:1189-1232. Goldstein A, Kapelner A, Bleich J, Pitkin E (2015) Peeking inside the black
    box. Journal of Computational and Graphical Statistics 24:44-65.

    See Also
    --------
    rforest, importance

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x1": r.normal(size=200), "x2": r.normal(size=200)}
    >>> data["y"] = data["x1"] + r.normal(size=200)
    >>> survx.partial_dependence(survx.rforest("y ~ x1 + x2", data, ntree=100, rng=1), "x1", ngrid=5).average.shape
    (5, 1)
    """
    f = _forest(object, "partial_dependence")
    if f.family == "unsupervised":
        raise InvalidInputError("an unsupervised forest has no response to show; use proximity()")
    names = f.covariates
    own = [variable] if isinstance(variable, str) else list(variable) if isinstance(variable, (list, tuple, np.ndarray)) else []
    if len(own) not in (1, 2) or any(not isinstance(v, str) or v not in names for v in own) or len(set(own)) < len(own):
        raise InvalidInputError(f"variable must be one or two of: {', '.join(names)}")
    ngrid, max_ice = count(ngrid, "ngrid", 2), count(max_ice, "max_ice", 2)
    v, outcomes, times, cause, ylab, turned = _shown(f, type, times, cause)
    X, j = complete_x(f), [names.index(k) for k in own]
    if np.isnan(X).any():
        raise InvalidInputError("partial dependence needs complete covariates")
    (grid, label), finish = _grid(f, j[0], ngrid), lambda M: _ew.ew(_ew.COMPLEMENT, rows_first(M)) if turned else M
    out = dict(variable=own, outcomes=list(outcomes), times=times, cause=cause, ylab=ylab, family=f.family, x=label, observed=f.X[:, j[0]], factor=own[0] in f.xlevels)
    if len(own) == 2:
        g2, y = _grid(f, j[1], min(ngrid, 15))
        surface = np.empty((len(grid), len(g2), len(outcomes)))
        for k, value in enumerate(g2):
            Z = X.copy()
            Z[:, j[1]] = value
            surface[:, k, :] = finish(_partial(f, v, Z, j[0], grid, False)[0])
        return SurvXPartial(**out, y=y, surface=surface, observed2=f.X[:, j[1]], factor2=own[1] in f.xlevels)
    out["average"] = finish(_partial(f, v, X, j[0], grid, False)[0])
    if ice:
        rows = np.unique(_ew.ew(_ew.ROUND, _core.seq(1, f.n, max_ice))).astype(int) - 1 if f.n > max_ice else np.arange(f.n)
        out["ice"] = finish(_partial(f, v, X[rows], j[0], grid, True)[1])
    return SurvXPartial(**out)


# ---------------------------------------------------------------------------------------------- proximity
@public()
def proximity(object, oob=False):
    """Proximities of the rows of a forest.

    The share of the trees in which two rows fall in the same terminal node (Breiman 2001; Shi and Horvath 2006). It shows which rows the forest treats as alike, for example to cluster them.

    Parameters
    ----------
    object : SurvXForest
        A forest of :func:`rforest`.
    oob : bool
        Only the trees in which both rows are out of bag.

    Returns
    -------
    numpy.ndarray
        A symmetric matrix with one row and column per row of the data; for an unsupervised forest of the observed rows.

    Notes
    -----
    ``P[i, j] = 0.4``: the rows i and j reach the same terminal node in 40 percent of the trees. ``1 - P`` can be used as a distance for clustering or scaling. The values depend on `nodesize`:
    larger nodes give larger proximities. The matrix is limited to 20000 rows.

    References
    ----------
    Breiman L (2001) Random forests. Machine Learning 45:5-32. Shi T, Horvath S (2006) Unsupervised learning with random forest predictors. Journal of Computational and Graphical Statistics
    15:118-138.

    See Also
    --------
    rforest

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x1": r.normal(size=50), "x2": r.normal(size=50)}
    >>> survx.proximity(survx.rforest("~ x1 + x2", data, ntree=100, rng=1)).shape
    (50, 50)
    """
    f = _forest(object, "proximity")
    n = f.n
    if n > 20000:
        raise InvalidInputError("proximity() gives an n x n matrix; it is limited to 20000 rows")
    P = np.empty(n * n)
    check(lib.sc_rf_proximity(n, f.ntree, f.leaf, f.inbag, int(oob), f.settings["threads"], P), "random forest")
    P = P.reshape(n, n)
    return P[: n // 2, : n // 2].copy() if f.family == "unsupervised" else P
