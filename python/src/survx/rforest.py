"""rforest(): random forests for survival, competing risks, numbers, classes, ordered classes, several responses and no response (r/R/zzh-forest-core.R, zzh-forest-methods.R).

The trees are grown, dropped down and averaged in the C++ core (sc_rf_*; sources are listed there and in sx_references("rforest")): this module prepares the data, puts the blocks of
trees one after another, builds the object and names the predictions."""

import numpy as np

from . import _core, _ew, _render
from . import _format as fmt
from ._args import _numbers, public
from ._errors import InvalidInputError, InvalidTypeError, NoEventsError, SurvXError, check, warn
from ._formula import Terms, _all_vars, model_frame, refuse_offset, terms_formula, update_formula, written_out
from ._lib import lib
from ._plot._figure import figure
from ._references import TOPICS
from ._result import Result
from ._reval import Env, evaluate
from ._rlang import call_name, deparse, parse_formula
from ._rng import resolve_seed
from ._rvalues import Char, Factor, Matrix, as_factor, column_names, droplevels, length, row_na
from ._settings import Record
from .event import Event, Interval
from .methods import upper_quantile
from .nonparametric import _call_text
from .pseudo import pseudo_observations
from .results import NamedMatrix, NamedVector, RList, Table

RULES = dict(logrank=0, logrankscore=1, maxstat=2, cindex=3, conserve=5, gray=6, logrankcr=7, variance=8, gini=9, hellinger=10, covariance=11, ctree=12, quantile=8) | {"bs.gradient": 4}
FAMILIES = dict(survival=0, competing=1, regression=2, classification=3, multivariate=4, moment=5)
NAMES = dict(survival="survival forest", competing="competing-risks forest", regression="regression forest", classification="classification forest", ordinal="ordinal forest",
             multivariate="multivariate forest", unsupervised="unsupervised forest", pseudo="pseudo-value forest")
SAMPLES = ("subsample", "bootstrap", "none", "balanced")
RULES_OF = dict(survival=("logrank", "logrankscore", "maxstat", "cindex", "bs.gradient", "conserve", "ctree"), competing=("gray", "logrankcr"),
                regression=("variance", "maxstat", "ctree", "quantile"), classification=("gini", "hellinger", "ctree"), multivariate=("variance", "ctree"))
TYPES = dict(survival=("survival", "chf", "risk", "mortality", "years_lost", "pooled", "leaf"), competing=("cif", "cschf", "survival", "years_lost", "leaf"),
             regression=("response", "quantile", "weights", "leaf"), classification=("prob", "class", "leaf"), ordinal=("class", "score", "leaf"), multivariate=("response", "leaf"),
             unsupervised=("leaf",), pseudo=("response", "leaf"))
EVENTS = ("survival", "competing")
WHATS = ("error", "importance", "depth", "map", "partial", "surface", "curves", "calibration", "groups", "performance", "risk", "observed", "confusion", "proximity")
NAN = float("nan")
TREE = ("tree_start", "var", "left", "right", "coef_start", "coef_n", "level_start", "coef_var", "cut", "miss", "gain", "coef_val", "level_bits")
REAL = frozenset(("cut", "miss", "gain", "coef_val"))


# ---------------------------------------------------------------------------------------------- calls of the core
def tree_args(f):
    """The arrays of the trees in the order of the C signatures."""
    return (f.ntree, *(f.trees[k] for k in TREE))


def rows_first(M, kind=np.float64):
    return np.ascontiguousarray(M, dtype=kind)


def grow(family, rule, X, xtype, Y, ytype, ntree, ip, dp, id=None, cluster=None, w=None, cause_w=None, threads=1, seed=0):
    """ntree trees in blocks with bounded buffers; the random numbers do not depend on the size of the blocks."""
    (n, p), q, X, Y = X.shape, Y.shape[1], rows_first(X), rows_first(Y)
    group, oblique, top = int(ip[7]), int(ip[9]), 2 ** 31 - 1
    block = max(group, 16 // group * group)
    words = (int(xtype.max()) - 1) // 32 + 1 if (xtype >= 2).any() else 0
    parts, start, inbag, before = {k: [] for k in TREE[1:]}, [], [], [0, 0, 0]
    for b0 in range(0, ntree, block):
        nb = min(block, ntree - b0)
        cap = (min(top, 2 * n * nb), min(top, n * nb * oblique) if oblique else 1, min(top, n * nb * words) if words else 1)
        size_of = lambda k: cap[1] if k in ("coef_var", "coef_val") else cap[2] if k == "level_bits" else cap[0]
        own = {k: np.empty(size_of(k), dtype=np.float64 if k in REAL else np.int32) for k in TREE[1:]}
        first, bag, size = np.empty(nb + 1, dtype=np.int32), np.empty(nb * n, dtype=np.int32), np.zeros(3, dtype=np.int32)
        check(lib.sc_rf_grow(family, rule, n, p, q, X, xtype, Y, ytype, id, cluster, w, cause_w, ip, dp, b0, nb, seed, threads, *cap, first, *(own[k] for k in TREE[1:7]),
                             own["cut"], own["miss"], own["gain"], own["coef_var"], own["coef_val"], own["level_bits"], bag, size), "growing the forest")
        nodes, coefs, bits = map(int, size)
        for k, v in own.items():
            v = v[:coefs if k in ("coef_var", "coef_val") else bits if k == "level_bits" else nodes].copy()
            if k in ("coef_start", "level_start"):                         # places in the joined arrays; -1: none
                v[v >= 0] += before[1 if k == "coef_start" else 2]
            parts[k].append(v)
        start.append(first[:-1] + before[0])
        inbag.append(bag)
        before = [before[0] + nodes, before[1] + coefs, before[2] + bits]
    trees = {k: np.concatenate(v) for k, v in parts.items()}
    trees = {k: v if len(v) else np.zeros(1, dtype=v.dtype) for k, v in trees.items()}
    return {"tree_start": np.concatenate([*start, np.array([before[0]])]).astype(np.int32), **trees}, np.concatenate(inbag)


def drop_down(trees, ntree, X, xtype, threads=1):
    """The terminal node of every row in every tree: m x ntree, row after row."""
    leaf = np.empty(len(X) * ntree, dtype=np.int32)
    if len(X):
        check(lib.sc_rf_apply(ntree, *(trees[k] for k in TREE), X.shape[1], xtype, len(X), rows_first(X), threads, leaf), "random forest")
    return leaf


def fitted_y(f):
    """The responses on which the trees were grown: the scores of the classes for an ordinal forest."""
    return f.extra["ordinal"]["score"][f.Y[:, 0].astype(int)].reshape(-1, 1) if f.family == "ordinal" else f.Y


class Values:
    """Estimates of the terminal nodes: nodes x d, one node after another."""

    def __init__(self, value, d):
        self.value, self.d = value, d

    def columns(self, at):
        return Values(rows_first(self.value.reshape(-1, self.d)[:, at]).reshape(-1), len(at))


def node_values(f, estimand, grid=None, weight=None, horizon=0.0):
    Y, ng = rows_first(fitted_y(f)), 0 if grid is None else len(grid)
    d = {0: ng, 1: ng, 2: ng * f.ncause, 3: ng * f.ncause, 4: 1, 5: f.ncause}.get(estimand) or sum(max(int(k), 1) for k in f.ytype)
    out = np.empty(len(f.trees["var"]) * d)
    check(lib.sc_rf_leaf_values(estimand, *tree_args(f), len(Y), Y.shape[1], Y, f.ytype, f.leaf, f.inbag, int(f.settings["honesty"]), ng, grid, weight, float(horizon), f.ncause,
                                f.settings["threads"], out), "random forest")
    return Values(out, d)


def average(f, v, leaf, m, oob=False, tree=False):
    """Averages over the trees (m x d), and with tree the values of every tree (ntree x m x d)."""
    out, each = np.empty(m * v.d), np.empty(f.ntree * m * v.d) if tree else None
    if m:
        check(lib.sc_rf_average(*tree_args(f), v.d, v.value, m, leaf, f.inbag, int(oob), f.settings["threads"], out, each), "random forest")
    return out.reshape(m, v.d), each


def weighted(f, type, leaf, m, oob=False, grid=None, Y=None, tree=False):
    """Estimates from the weights of the forest: the weights, quantiles, effects, the pooled Kaplan-Meier estimate."""
    Y = rows_first(f.Y if Y is None else Y)
    width = len(Y) if type == 0 else len(grid) if type in (1, 5) else 1
    out, each = np.empty(m * width), np.empty(f.ntree * m) if tree else None
    if m:
        check(lib.sc_rf_weighted(type, *tree_args(f), len(Y), Y.shape[1], Y, f.leaf, f.inbag, int(f.settings["honesty"]), m, leaf, int(oob), 0 if grid is None else len(grid), grid,
                                 f.settings["threads"], out, each), "random forest")
    return out.reshape(m, width), each


def variance(f, tree, m):
    """The variance of the forest estimate at m points from the values of the trees."""
    out = np.empty(m)
    if m:
        check(lib.sc_rf_variance(f.ntree, m, f.n, rows_first(tree), f.inbag, ("infjack", "jackboot", "littlebags").index(f.settings["variance"]), f.settings["bags"],
                                 int(f.settings["sample"] in ("subsample", "none")), f.settings["threads"], out), "random forest")
    lost = int(np.count_nonzero(np.isnan(out)))
    if lost:
        warn(f"{lost} of {m} standard errors are not available: the number of trees is too small to separate the variance from the simulation error; grow more trees (ntree) or "
                      "use little bags (bags=20)")
    return out


# ---------------------------------------------------------------------------------------------- arguments and data
def count(x, name, low=1, none=False):
    if x is None and none:
        return None
    v = _numbers(x)
    if not v or len(v) != 1 or not np.isfinite(v[0]) or v[0] < low or v[0] >= 2**31 or not v[0].is_integer():
        raise (InvalidTypeError if v is None else InvalidInputError)(f"{name} must be a whole number of at least {low}" + (" and at most 2147483647" if v and v[0] >= 2**31 else ""))
    return int(v[0])


def share(x, name, high=1):
    v = _numbers(x)
    if not v or len(v) != 1 or not 0 < v[0] <= high:
        raise (InvalidTypeError if v is None else InvalidInputError)(f"{name} must be a number in (0, {high}]")
    return v[0]


def _codes(v, n, name):
    """Codes 0, 1, ... in the order of appearance."""
    if v is None:
        return None
    v = np.asarray(v, dtype=object)
    if v.ndim != 1 or len(v) != n:
        raise InvalidInputError(f"{name} must have one value per row of data ({n})")
    if any(k is None or k != k for k in v):
        raise InvalidInputError(f"{name} has missing values")
    seen = {}
    return np.array([seen.setdefault(k, len(seen)) for k in v.tolist()], dtype=np.int32)


def options(s, ncause, probs=None, moment=0):
    """The integer and double options of sc_rf_grow."""
    probs = [] if probs is None else list(probs)
    ip = [s["mtry"], s["nodesize"], s["minevent"], s["nodedepth"], s["nsplit"], ("bootstrap", "subsample", "none", "balanced").index(s["sample"]), int(s["honesty"]), s["bags"],
          int(s["splitmethod"] == "extratrees"), s["oblique"] if s["splitmethod"] == "oblique" else 0, ncause, moment, len(probs)]
    return np.array(ip, dtype=np.int32), np.array([s["sample_fraction"], s["honesty_fraction"], s["alpha"], s["minprop"], *(probs or [0.0])])


def _encode(mf, labels, levels=None):
    """The covariates as numbers with the types of the core: 0 numeric, 1 ordered, k nominal with k levels."""
    X, xtype, found = np.full((mf.nrow, len(labels)), NAN), np.zeros(len(labels), dtype=np.int32), {}
    for j, name in enumerate(labels):
        v = mf[name]
        if isinstance(v, Matrix):
            raise InvalidInputError(f"the covariate '{name}' is a matrix; give its columns as separate covariates")
        v = as_factor(v) if isinstance(v, Char) else v
        known = None if levels is None else levels.get(name)
        if isinstance(v, Factor) and not v.logical:
            if levels is not None and known is None:
                raise InvalidInputError(f"newdata: '{name}' was numeric when the forest was grown and is a factor or character in newdata")
            codes = v.codes
            if known is not None:
                used = v.labels()
                new = list(dict.fromkeys(k for k in used if k is not None and k not in known["levels"]))
                if new:
                    raise InvalidInputError(f"new levels of {name} that the forest has not seen: {', '.join(new)}")
                at = {k: i for i, k in enumerate(known["levels"])}
                codes, v = np.array([-1 if k is None else at[k] for k in used], dtype=np.int32), Factor([], known["levels"], known["ordered"])
            found[name] = {"levels": list(v.levels), "ordered": bool(v.ordered)}
            X[:, j] = np.where(codes < 0, NAN, codes)
            xtype[j] = 1 if v.ordered else len(v.levels) if len(v.levels) >= 2 else 0
        else:
            if known is not None:
                raise InvalidInputError(f"{name} was a factor when the forest was grown")
            x = np.where(v.codes < 0, NAN, v.codes) if isinstance(v, Factor) else np.asarray(v, dtype=np.float64)
            if np.isinf(x).any():
                raise InvalidInputError(f"{name} has infinite values")
            X[:, j] = x
    return X, xtype, found


class _Data:
    """The variables of a formula: the covariates as a frame, the response as it was given."""

    def __init__(self, formula, data, leave=()):
        node = parse_formula(formula)
        left, right = (node.args[0] if len(node.args) == 2 else None), node.args[-1]
        self.unsupervised = left is None
        self.multi = not self.unsupervised and call_name(left) in ("cbind", "mixed")
        skip = {*leave, *(() if left is None else _all_vars(left))}                # not covariates of a dot
        tt = terms_formula(parse_formula("~ " + deparse(right)), specials=("strata", "cluster", "tt", "frailty"), data_names=[str(k) for k in column_names(data) if str(k) not in skip])
        if tt.offset:
            refuse_offset(tt)
        if any(tt.specials.values()):
            raise InvalidInputError("strata(), cluster(), tt() and frailty() are not used in forests: trees find interactions and time trends themselves; give clusters with cluster=")
        if any(k > 1 for k in tt.order):
            raise InvalidInputError("interaction terms are not needed in a forest: trees find interactions themselves")
        if not tt.term_labels:
            raise InvalidInputError("the formula has no covariates")
        self.mf = model_frame(tt, data, na_action="pass")
        self.formula = deparse(written_out(node, [str(k) for k in column_names(data) if str(k) not in skip]))        # a dot as the columns it stands for
        self.terms, self.labels, self.y, self.names = terms_formula(parse_formula(self.formula)), list(self.mf.terms.var_names), None, []
        self.covariates = self.mf.terms
        if left is not None:
            env = Env(data)
            parts = left.args if self.multi else [left]
            self.y = [evaluate(k, env) for k in parts]
            self.names = [str(m) if m else deparse(k) for k, m in zip(parts, left.names)] if self.multi else [deparse(left)]
            self.y = self.y if self.multi else self.y[0]


def _response(y, n):
    """One response variable as a factor or as numbers."""
    y = as_factor(y) if isinstance(y, Char) or isinstance(y, Factor) and y.logical else y
    if not (isinstance(y, Factor) or isinstance(y, np.ndarray) and y.ndim == 1 and y.dtype.kind in "iuf"):
        return None
    return y if len(y) == n else None


# ---------------------------------------------------------------------------------------------- estimates of a grown forest
def main_values(f):
    """The quantity whose out-of-bag error and importance are reported: mortality, years lost to each cause, the response or the class probabilities."""
    if f.family == "survival":
        return node_values(f, 4, f.utimes, f.ucount)
    return node_values(f, 5, horizon=_core.reduce(_core.MAX, f.time)) if f.family == "competing" else node_values(f, 6)


def imbalanced(f):
    return f.family == "classification" and (f.settings["class_rule"] == "rfq" or f.settings["sample"] == "balanced")


def specs(f, measure="default"):
    """The error measures of every outcome: ((measure, prediction column, response column, classes, cause), label). With imbalanced classes the geometric mean of the class rates replaces
    the misclassification (O'Brien and Ishwaran 2019)."""
    if measure == "report":
        return specs(f, "misclass") + (specs(f, "gmean") if imbalanced(f) else [])
    if measure == "default":
        measure = "gmean" if imbalanced(f) else "misclass"
    if f.family == "survival":
        return [((3, 0, 0, 0, 1), "1 - C")]
    if f.family == "competing":
        return [((3, k - 1, 0, 0, k), f"1 - C, cause {k}") for k in range(1, f.ncause + 1)]
    if f.family in ("regression", "ordinal") or f.family == "pseudo" and len(f.ytype) == 1:
        return [((0, 0, 0, 0, 0), "mean squared error")]
    out, col = [], 0
    for j, k in enumerate(map(int, f.ytype)):
        name = f", {f.ynames[j]}" if len(f.ytype) > 1 else ""
        code, label = {"misclass": (2, "misclassification"), "brier": (1, "Brier score"), "gmean": (4, "1 - G-mean")}[measure] if k >= 2 else (0, "mean squared error")
        out.append(((code, col, j, k if k >= 2 else 0, 0), label + name))
        col += max(k, 1)
    return out


def decide(f, x):
    """class_rule "rfq": the ratio of the class probability to the share of the class (O'Brien and Ishwaran 2019); x: one node or row after another."""
    return _ew.ew(_ew.DIV, x, np.resize(f.extra["prior"], x.shape)) if f.settings["class_rule"] == "rfq" else x


def error_value(f, pred, measure="report", Y=None):
    if measure != "brier" and f.family == "classification":
        pred = decide(f, rows_first(pred).reshape(-1)).reshape(pred.shape)
    Y, pred, own, out = rows_first(fitted_y(f) if Y is None else Y), rows_first(pred), specs(f, measure), []
    for code, _ in own:
        v = np.empty(1)
        check(lib.sc_rf_error(*pred.shape, pred, Y.shape[1], Y, *code, v), "random forest")
        out.append(float(v[0]))
    return NamedVector(out, [k for _, k in own])


def error_path(f, nstep=50):
    """The error of the out-of-bag ensemble against the number of trees."""
    v = main_values(f)
    if f.family == "classification":
        v.value = decide(f, v.value)
    _, tree = average(f, v, f.leaf, f.n, True, True)
    block = max(1, f.ntree // nstep)
    nstep, Y, own = f.ntree // block, rows_first(fitted_y(f)), specs(f, "report")
    out = np.empty((nstep, len(own)))
    for j, (code, _) in enumerate(own):
        e = np.empty(nstep)
        check(lib.sc_rf_error_path(f.ntree, f.n, v.d, tree, f.inbag, code[0], Y.shape[1], Y, *code[1:], block, nstep, e), "random forest")
        out[:, j] = e
    return np.arange(1, nstep + 1) * block, out, [k for _, k in own]


def limits(est, var, level, low=None, high=None):
    """Estimate, standard error and normal limits, kept inside the possible values."""
    se = _ew.ew(_ew.SQRT, var)
    half = _ew.ew(_ew.MUL, se, upper_quantile(level))
    lower, upper = _ew.ew(_ew.SUB, est, half), _ew.ew(_ew.ADD, est, half)
    return se, lower if low is None else np.where(np.isnan(lower), NAN, _ew.ew(_ew.PMAX, lower, low)), upper if high is None else np.where(np.isnan(upper), NAN, _ew.ew(_ew.PMIN, upper, high))


def _ordinal_sets(X, xtype, y, J, o, cluster, weights, threads, seed, equal, nset=100, nperm=100, ntree=30, nbest=10):
    """Hornung (2020): the sets of class scores whose small forests predict the classes best are averaged."""
    border, score = np.empty(nset * (J + 1)), np.empty(nset * J)
    check(lib.sc_rf_ordinal_sets(J, nset, nperm, seed, border, score), "random forest")
    border, score = border.reshape(nset, J + 1), score.reshape(nset, J)
    shares = np.ones(J) if equal else np.array([np.count_nonzero(y == k) for k in range(J)], dtype=np.float64)
    weight, perf = _ew.ew(_ew.DIV, shares, float(J if equal else len(y))), np.empty(nset)
    for k in range(nset):
        Yk = score[k, y].reshape(-1, 1)
        trees, inbag = grow(FAMILIES["regression"], RULES["variance"], X, xtype, Yk, np.zeros(1, dtype=np.int32), ntree, *o, None, cluster, weights, None, threads, _core.stream(seed, k + 1))
        leaf = drop_down(trees, ntree, X, xtype, threads)
        probe = SurvXForest(family="regression", Y=Yk, ytype=np.zeros(1, dtype=np.int32), n=len(X), ncause=1, trees=trees, ntree=ntree, inbag=inbag, leaf=leaf,
                            settings={"honesty": False, "threads": threads})
        hat = _ordinal_class(average(probe, node_values(probe, 6), leaf, len(X), True)[0][:, 0], border[k])
        use, v = hat >= 0, np.empty(1)
        check(lib.sc_rf_ordinal_performance(int(np.count_nonzero(use)), J, y[use].astype(np.int32), hat[use], weight, v), "random forest")
        perf[k] = v[0]
    best = np.argsort(-perf, kind="stable")[:min(nbest, nset)]
    b = _core.col_means(border[best])
    return {"border": b, "score": np.array([lib.sc_qnorm(v) for v in _ew.ew(_ew.MUL, _ew.ew(_ew.ADD, b[:-1], b[1:]), 0.5)]), "performance": perf}


def _ordinal_class(z, border):
    out = np.empty(len(z), dtype=np.int32)
    if len(z):
        check(lib.sc_rf_ordinal_class(len(z), len(border) - 1, rows_first(z), border, out), "random forest")
    return out


# ---------------------------------------------------------------------------------------------- the class
class SurvXForest(Result):
    """The result of :func:`rforest`. Attributes: ``family``, ``splitrule``, ``n``, ``ntree``, ``ncause``, ``error`` (out-of-bag error), ``oob`` (out-of-bag predictions of the rows), ``X`` and
    ``xlevels`` (covariates as numbers and the levels of the factors), ``Y``, ``ylevels``, ``ynames``, ``time``, ``status``, ``weights``, ``cluster``, ``id``, ``grid`` (times of the
    curves), ``settings`` (the arguments as they were used), ``trees``, ``inbag`` and ``leaf`` (the trees as flat arrays), ``extra`` and ``model_call``."""
    _r_class = "SurvXForest"
    _slots = ("model_call", "terms", "family", "splitrule", "X", "xtype", "xlevels", "Y", "ytype", "ylevels", "ynames", "time", "status", "weights", "cluster", "id", "n", "ncause", "trees", "ntree",
              "inbag", "leaf", "grid", "utimes", "ucount", "settings", "oob", "error", "extra", "covariates", "_rhs", "_call", "_data")
    _WHY = {"coef": "it has no parameters; see importance() and partial_dependence()", "vcov": "it has no parameters; predict(se_fit=True) gives standard errors of predictions",
            "confint": "it has no parameters; predict(se_fit=True) gives limits of predictions", "logLik": "it has no likelihood; compare forests by their out-of-bag error",
            "anova": "there is no likelihood; compare out-of-bag errors or use assess()",
            "simulate": "it does not specify a distribution to draw from; use sim_surv() for simulated data"}

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for a forest: {self._WHY.get(generic, 'it has no likelihood; compare forests by their out-of-bag error')}"

    def _method_keys(self):
        return list(TOPICS["rforest"])

    def _with(self, **changes):
        """The same forest with other trees or data, for the forests that are grown again."""
        out = object.__new__(type(self))
        out.__dict__.update({**self.__dict__, **changes})
        return out

    def __getstate__(self):                                         # the data of the user stay with the user
        return {**self.__dict__, "_data": None}

    @property
    def entry(self):
        """Entry times, None without delayed entry."""
        return self.Y[:, 2] if self.family in EVENTS and self.Y.shape[1] > 2 else None

    def nobs(self):
        """The number of rows."""
        return self.n // 2 if self.family == "unsupervised" else self.n

    def formula(self):
        """The formula."""
        return self._call[1]

    def model_matrix(self):
        """The covariates as numbers; factors as the codes 0, 1, ... of their levels."""
        return NamedMatrix(self.X, None, self.covariates)

    @public()
    def residuals(self):
        """Regression forests: observed minus out-of-bag prediction."""
        if self.family not in ("regression", "pseudo") or self.settings["sample"] == "none":
            raise InvalidInputError('residuals() is defined for regression forests only (observed minus out-of-bag prediction); for Event() responses see plot(what="calibration")')
        out = _ew.ew(_ew.SUB, rows_first(self.Y), rows_first(self.oob))
        return out[:, 0] if out.shape[1] == 1 else NamedMatrix(out, None, self.ynames)

    def to_frame(self):
        """The out-of-bag predictions of the rows as a pandas data frame."""
        if self.oob is None:
            raise InvalidInputError("an unsupervised forest has no predictions; use proximity()")
        k = self.oob.shape[1]
        names = {"survival": ["mortality"], "competing": [f"years_lost.{j}" for j in range(1, k + 1)], "classification": self.ylevels and self.ylevels[0],
                 "multivariate": [f"oob.{j}" for j in range(1, k + 1)]}.get(self.family) or (self.ynames if k > 1 else ["prediction"])
        return Table({a: self.oob[:, j] for j, a in enumerate(names)}).to_frame()

    def update(self, formula=None, data=None, **changes):
        """The forest grown again with changes: a formula in which ``.`` stands for the old side, other data, or any argument of rforest()."""
        fn, old, args = self._call
        data = self._data if data is None else data
        if data is None:
            raise InvalidInputError("update(): a copied or stored fit does not hold its data; give data")
        return fn(old if formula is None else update_formula(old, formula), data, **{**args, **changes})

    # ---- print, summary
    def _lines(self):
        s, name, x = self.settings, NAMES[self.family], self.extra
        out = [name[0].upper() + name[1:], ""]
        events = "" if self.status is None else ", events: " + (
            ", ".join(f"cause {k}: {np.count_nonzero(self.status == k)}" for k in range(1, self.ncause + 1)) if self.family == "competing" else str(np.count_nonzero(self.status > 0)))
        out.append(f"Rows: {self.nobs()}, covariates: {self.X.shape[1]}{events}")
        out.append(f"Trees: {self.ntree}, covariates tried per node: {s['mtry']}, smallest terminal node: {s['nodesize']}")
        out.append(f"Splits: {self.splitrule}" + (f", {s['splitmethod']}" if s["splitmethod"] != "axis" else "") + (f", {s['nsplit']} random cut points" if s["nsplit"] > 0 else ", all cut points"))
        out.append("Rows per tree: " + {"subsample": f"{fmt.format_real([s['sample_fraction']])[0]} of the rows without replacement", "bootstrap": "bootstrap sample" if s["sample_fraction"] == 1 else f"{fmt.format_real([s['sample_fraction']])[0]} of the rows with replacement", "none": "all rows",
                                        "balanced": "the same number of every class, with replacement"}[s["sample"]] + (", honest" if s["honesty"] else ""))
        out += [{"rfq": "Class rule: probability relative to the share of the class (RFQ)", "vote": "Class rule: the class most trees predict"}[k] for k in [s["class_rule"]] if k != "highest"]
        if "missing" in x:
            out.append(f"Missing covariate values imputed: {np.count_nonzero(x['missing'])}")
        if self.error is not None:
            out += ["", "Out-of-bag error:", *(f"  {k}: {v}" for k, v in zip(self.error.names, _render.num(self.error.values, 4)))]
        return [*out, "", "Methods: Breiman (2001); Ishwaran et al. (2008, 2014). See sx_references()."]

    def __repr__(self):
        return "\n".join(self._lines())

    def summary(self):
        """The print and the covariates nearest to the root, as text that is printed."""
        from .forest_tools import min_depth
        from .scan import ScanSummary
        out = self._lines()
        if self.family != "unsupervised" and self.settings["sample"] != "none":
            d = min_depth(self)
            o = np.argsort(d["depth"], kind="stable")[:10]
            out += ["", "Covariates by minimal depth:", *fmt.print_frame(["variable", "depth", "selected"], [d["variable"][o], np.array(_render.num(d["depth"][o], 2), dtype=object),
                                                                         np.array(["TRUE" if v else "FALSE" for v in d["selected"][o]], dtype=object)], [""] * len(o)).split("\n")]
        return ScanSummary("\n".join(out))

    @figure(what=WHATS)
    def plot(self, d, what=None, variable=None, times=None, cause=None, newdata=None, rows=None, groups=None, level=0.95, conf=True, ice=True, importance=None, hide=None):
        """The figures of a forest.

        Parameters
        ----------
        what : str or None
            "error" (default): out-of-bag error against the number of trees; "importance"; "depth"; "map": importance against minimal depth; "partial": partial dependence; "surface": risk over
            time and a covariate; "curves": predicted curves of rows; "calibration", "groups", "performance", "risk": out-of-bag checks of the predicted risk; "observed" (regression);
            "confusion" (classes); "proximity" (the only figure of an unsupervised forest).
        variable : str or list of str
            "partial" (one or two covariates), "surface" (one); None: the covariate nearest to the root.
        times : float or None
            The horizon of "partial", "calibration", "groups" and "risk"; None: the median event time.
        cause : int or None
            Competing risks: the cause of the figure; None: 1.
        newdata, rows : data frame or dict, list of int
            "curves": the covariates of the curves, and their rows (0-based); None: rows of the training data with low, middle and high risk.
        groups : int or None
            Number of groups of "calibration" (10) and "groups" (3).
        level, conf : float, bool
            Level and presence of the pointwise bands.
        ice : bool
            "partial": also the curve of every row.
        importance : SurvXImportance or None
            For "importance" and "map": a result of importance(), so that it is not computed again.
        hide : str or list of str, or None
            Optional parts that are left out, such as "reference", "interval", "band", "rug", "stem", "ice", "line", "annotate", "threshold" or "legend".

        Returns
        -------
        FigureResult
        """
        from ._plot._forests import draw, forest_figure
        return draw(d, forest_figure(self, what, variable, times, cause, newdata, rows, groups, level, conf, ice, importance), hide)

    # ---- prediction
    def _new_x(self, newdata):
        miss = [v for v in dict.fromkeys(_all_vars(self._rhs.rhs)) if v not in [str(k) for k in column_names(newdata)] and v in self._used]
        if miss:
            raise InvalidInputError(f"newdata does not have the variables of the forest: {', '.join(miss)}")
        return _encode(model_frame(self._rhs, newdata, train=False, na_action="pass"), self.covariates, self.xlevels)[0]

    @property
    def _used(self):
        return {v for node in self._rhs.variables for v in _all_vars(node)}

    def _columns(self, v, leaf, m, oob, se, level, low=None, high=None):
        """The columns of the terminal values averaged over the trees, with se also their standard errors and limits."""
        out, tree = average(self, v, leaf, m, oob, se)
        if not se:
            return {"fit": out}
        tree, var = tree.reshape(self.ntree, m, v.d), np.empty((m, v.d))
        for j in range(v.d):
            var[:, j] = variance(self, tree[:, :, j], m)
        return dict(zip(("fit", "se", "lower", "upper"), (out, *limits(out, var, level, low, high))))

    def _horizon(self, times):
        if times is None:
            return _core.reduce(_core.MAX, self.time)
        t = _numbers(times)
        if not t or len(t) != 1 or not t[0] > 0:
            raise InvalidInputError("times must be one horizon for years lost")
        return t[0]

    @public()
    def predict(self, newdata=None, type=None, times=None, cause=None, probs=(0.1, 0.5, 0.9), se_fit=False, level=0.95):
        """Predictions of the forest.

        Parameters
        ----------
        newdata : data frame or dict of columns, or None
            None: out-of-bag predictions of the training rows, each from the trees that did not use the row.
        type : str or None
            Survival: "survival" (default), "chf" (cumulative hazard), "risk", "mortality", "years_lost", "pooled" (Kaplan-Meier estimate with the weights of the forest). Competing risks: "cif"
            (default), "cschf" (cause-specific cumulative hazards), "survival", "years_lost". Regression: "response", "quantile", "weights". Classes: "prob", "class". Ordered classes: "class",
            "score". Several responses, pseudo-values: "response". Every forest: "leaf", the terminal nodes.
        times : array-like or None
            Times of the curves; None: the grid of the forest. For "years_lost" one horizon; None: the largest observed time.
        cause : int or None
            Competing risks: one cause; None: all. For a survival forest ``cause=1`` without a type gives the risk.
        probs : array-like
            Levels of "quantile".
        se_fit : bool
            Also standard errors and limits, for curves, responses and probabilities; at least 50 trees.
        level : float
            Level of the limits.

        Returns
        -------
        NamedMatrix, array, or RList
            One row per row of newdata. With ``se_fit`` an RList of fit, se, lower and upper; with competing risks and no cause an RList with one element per cause.
        """
        types, surv = TYPES[self.family], self.family in EVENTS
        if type is None and self.family == "survival" and cause is not None:   # naming a cause asks for its cumulative incidence
            if _numbers(cause) != [1.0]:
                raise InvalidInputError("the forest has one event type: cause must be 1")
            type = "risk"
        type = types[0] if type is None else type
        if not isinstance(type, str) or type not in types:
            raise (InvalidInputError if isinstance(type, str) else InvalidTypeError)(f"type of a {NAMES[self.family]} must be one of: {', '.join(types)}")
        if se_fit and type not in ("survival", "chf", "risk", "cif", "cschf", "response", "prob"):
            raise InvalidInputError(f'standard errors are not available for type="{type}"')
        if se_fit and self.ntree < 50:
            raise InvalidInputError("standard errors need at least 50 trees")
        if self.family not in EVENTS and cause is not None:
            count(cause, "cause")
        p = _numbers(probs)
        if not p or not all(0 < k < 1 for k in p):
            raise InvalidInputError("probs must lie between 0 and 1")
        oob = newdata is None
        if oob:
            if self.settings["sample"] == "none" and type != "leaf":
                raise InvalidInputError('sample="none" gives no out-of-bag predictions; give newdata')
            leaf, m = self.leaf, self.n
        else:
            X = self._new_x(newdata)
            leaf, m = drop_down(self.trees, self.ntree, X, self.xtype, self.settings["threads"]), len(X)
        if type == "leaf":
            return leaf.reshape(m, self.ntree)
        named = lambda r, names, pick=slice(None): self._named({k: v[:, pick] for k, v in r.items()}, names, se_fit)
        if surv:
            return self._predict_events(type, times, cause, leaf, m, oob, se_fit, level, named)
        if self.family in ("regression", "pseudo"):
            if type == "weights":
                return weighted(self, 0, leaf, m, oob)[0]
            if type == "quantile":
                return NamedMatrix(weighted(self, 1, leaf, m, oob, np.array(p))[0], None, ["q" + k for k in fmt.format_real(p, trim=True)])
            r = self._columns(node_values(self, 6), leaf, m, oob, se_fit, level)
            if len(self.ytype) > 1:
                return named(r, self.ynames)
            r = {k: v[:, 0] for k, v in r.items()}
            return RList(r) if se_fit else r["fit"]
        if self.family == "ordinal":
            levels, vote = np.array([*self.ylevels[0], None], dtype=object), type == "class" and self.settings["class_rule"] == "vote"
            z, tree = average(self, node_values(self, 6), leaf, m, oob, vote)
            if type == "score":
                return z[:, 0]
            border = self.extra["ordinal"]["border"]
            if vote:                                              # the class that most trees predict (Hornung 2020, sec. 2.2)
                k = np.empty(m, dtype=np.int32)
                check(lib.sc_rf_ordinal_vote(self.ntree, m, len(levels) - 1, tree, self.inbag, int(oob), border, k), "random forest")
            else:
                k = _ordinal_class(z[:, 0], border)
            return levels[k]
        if self.family == "classification":
            r = self._columns(node_values(self, 6), leaf, m, oob, se_fit, level, 0.0, 1.0)
            if type == "prob":
                return named(r, self.ylevels[0])
            k, prob = np.empty(m, dtype=np.int32), rows_first(r["fit"])
            if m:
                check(lib.sc_rf_classify(*prob.shape, prob, self.extra.get("prior"), k), "random forest")
            return np.array([*self.ylevels[0], None], dtype=object)[k]
        return NamedMatrix(average(self, node_values(self, 6), leaf, m, oob)[0], None, response_names(self))

    @staticmethod
    def _named(r, names, se):
        r = {k: NamedMatrix(v, None, names) for k, v in r.items()}
        return RList(r) if se else r["fit"]

    def _predict_events(self, type, times, cause, leaf, m, oob, se, level, named):
        if self.family == "competing" and cause is not None:
            cause = count(cause, "cause")
            if cause > self.ncause:
                raise InvalidInputError(f"cause must be between 1 and {self.ncause}")
        if type == "mortality":
            return average(self, main_values(self), leaf, m, oob)[0][:, 0]
        if type == "years_lost":
            out = average(self, node_values(self, 5, horizon=self._horizon(times)), leaf, m, oob)[0]
            return out[:, 0] if self.family == "survival" else out[:, cause - 1] if cause is not None else NamedMatrix(out, None, [f"cause.{k}" for k in range(1, self.ncause + 1)])
        times = self.grid if times is None else np.array(_numbers(times), dtype=np.float64)
        if not len(times):
            raise InvalidInputError("times must be finite, non-negative numbers")
        grid, at = np.unique(times, return_inverse=True)
        names, ng = fmt.format_real(times, trim=True), len(grid)
        if type == "pooled":
            return NamedMatrix(weighted(self, 5, leaf, m, oob, grid)[0][:, at], None, names)
        if self.family == "survival":
            r = self._columns(node_values(self, 0 if type == "chf" else 1, grid), leaf, m, oob, se, level, 0.0, None if type == "chf" else 1.0)
            if type == "risk":
                turn = lambda v: _ew.ew(_ew.COMPLEMENT, rows_first(v))
                r = {"fit": turn(r["fit"]), **({"se": r["se"], "lower": turn(r["upper"]), "upper": turn(r["lower"])} if se else {})}
            return named(r, names, at)
        if type == "survival":
            return named(self._columns(node_values(self, 1, grid), leaf, m, oob, se, level, 0.0, 1.0), names, at)
        v, high = node_values(self, 2 if type == "cif" else 3, grid), 1.0 if type == "cif" else None
        causes = range(1, self.ncause + 1) if cause is None else [cause]
        if se:
            own = {k: named(self._columns(v.columns((k - 1) * ng + np.arange(ng)), leaf, m, oob, True, level, 0.0, high), names, at) for k in causes}
        else:
            out = average(self, v, leaf, m, oob)[0]
            own = {k: NamedMatrix(out[:, (k - 1) * ng + at], None, names) for k in causes}
        return own[cause] if cause is not None else RList({f"cause.{k}": q for k, q in own.items()})


def response_names(f):
    """The names of the columns of a prediction of several responses."""
    return [n for name, k, lv in zip(f.ynames, f.ytype, f.ylevels or [None] * len(f.ytype)) for n in ([f"{name}:{a}" for a in lv] if k >= 2 else [name])]


# ---------------------------------------------------------------------------------------------- rforest()
SPLITS = ("axis", "extratrees", "oblique")


@public(splitmethod=SPLITS, sample=SAMPLES, class_rule=("highest", "rfq", "vote"), ordinal_performance=("proportional", "equal"), na_action=("refuse", "impute"))
def rforest(formula, data, ntree=500, mtry=None, nodesize=None, nodedepth=None, splitrule=None, splitmethod="axis", nsplit=10, oblique=None, cause_weights=None, sample="subsample",
            class_rule="highest", ordinal_performance="proportional", sample_fraction=None, honesty=False, honesty_fraction=0.5, bags=1, weights=None, cluster=None, id=None, na_action="refuse",
            nimpute=2, bs_prob=0.9, quantiles=(0.1, 0.5, 0.9), alpha=0.05, minprop=0.1, ntime=150, pseudo_time=None, pseudo_cause=1, threads=1, rng=None):
    """Random forests for survival, competing risks and other outcomes.

    The response of the formula decides the kind of forest: ``Event(time, status)`` gives a survival forest (status 0/1) or a competing-risks forest (status 0, 1, 2, ...); a number a
    regression forest; a categorical or text a classification forest; an ordered categorical an ordinal forest; ``cbind()`` or ``mixed()`` of several responses a multivariate forest; a formula
    without a response an unsupervised forest.

    Use it when the form of the dependence on the covariates (non-linear effects, interactions, effects that change with time) is not known and prediction matters more than a few
    interpretable coefficients. Do not use it to test an effect or to report a hazard ratio (:func:`cox`, :func:`fg`).

    Parameters
    ----------
    formula : str
        ``"response ~ covariates"``. Interactions need not be written; factors are split natively.
    data : pandas or polars data frame, or dict of columns
        Rows with a missing response are left out.
    ntree : int
        Number of trees.
    mtry : int or None
        Covariates tried at every node; None: the square root of their number, rounded up, and a third for regression and several responses.
    nodesize : int or None
        Smallest size of a terminal node; None: 15 (survival, competing risks), 10 (classes), 5 (regression), 1 (classes with ``sample="bootstrap"``).
    nodedepth : int or None
        Largest depth of a tree; None: no limit.
    splitrule : str or None
        Split statistic, the first one by default. Survival: "logrank", "logrankscore", "maxstat", "cindex", "bs.gradient", "conserve", "ctree". Competing risks: "gray", "logrankcr".
        Regression: "variance", "maxstat", "ctree", "quantile". Classes: "gini", "hellinger", "ctree". Several responses: "covariance" (numbers only), "variance", "ctree".
    splitmethod : {"axis", "extratrees", "oblique"}
        Splits on one covariate, with cut points drawn uniformly (Geurts et al. 2006), or on a linear combination of covariates (Jaeger et al. 2024).
    nsplit : int
        Cut points tried per covariate, drawn at random; 0: all.
    oblique : int or None
        Covariates per oblique split; None: `mtry`.
    cause_weights : array-like or None
        Weights of the causes in the split rule of a competing-risks forest; ``[1, 0]`` splits for cause 1 alone.
    sample : {"subsample", "bootstrap", "none", "balanced"}
        The rows of a tree: `sample_fraction` of them without replacement, with replacement, all rows (no out-of-bag predictions), or as many of every class as the rarest one has.
    class_rule : {"highest", "rfq", "vote"}
        The most probable class; the class with the largest ratio of its probability to its share (O'Brien and Ishwaran 2019); ordinal forests: the class that most trees predict.
    ordinal_performance : {"proportional", "equal"}
        Weights of the classes in the choice of the scores of an ordinal forest (Hornung 2020, eqs. 2-3).
    sample_fraction : float or None
        Rows drawn for every tree, as a share of all rows; None: 0.632 without replacement and 1 with replacement, the bootstrap sample of Breiman (2001). Without effect for "none" and
        "balanced".
    honesty, honesty_fraction : bool, float
        Divide the rows of a tree into a part that chooses the splits, of this share, and a part that gives the estimates (Athey et al. 2019).
    bags : int
        Trees per group of the little bags variance (Athey et al. 2019); 1: standard errors by the infinitesimal jackknife (Wager et al. 2014), which needs many trees.
    weights : array-like or None
        Sampling weights of the rows.
    cluster : array-like or None
        Cluster of every row; whole clusters are drawn.
    id : array-like or None
        Subject of every row for time-varying covariates, with ``Event(stop, status, entry=start)``.
    na_action : {"refuse", "impute"}
        Stop when a covariate is missing, or adaptive tree imputation (Ishwaran et al. 2008).
    nimpute : int
        Rounds of imputation.
    bs_prob : float
        For ``splitrule="bs.gradient"``: the share that fixes the time of the Brier score in a node.
    quantiles : array-like
        For ``splitrule="quantile"``: the levels that the splits are chosen for.
    alpha, minprop : float
        Level of the tests of "ctree" and "maxstat"; smallest share of a daughter node of "maxstat".
    ntime : int or None
        Points of the time grid of the curves; None: every event time.
    pseudo_time, pseudo_cause : array-like or None, int
        One or more horizons: a regression forest of the jackknife pseudo-values of the cumulative incidence of the cause (Mogensen and Gerds 2013).
    threads : int
        Number of threads, at most 1024; the results do not depend on it.
    rng : int or numpy.random.Generator
        Required. A whole number gives the forest of R with ``rng = "core"`` and that seed.

    Returns
    -------
    SurvXForest
        With ``predict()``, ``summary()``, ``plot(what)``, ``to_frame()``, ``residuals()`` (regression) and ``update()``; :func:`importance`, :func:`min_depth`, :func:`partial_dependence` and
        :func:`proximity` work on it.

    Notes
    -----
    The printed out-of-bag error is one minus Harrell's C for survival and competing risks (0.5 is chance), the mean squared error for numbers and the share of misclassified rows for classes.
    An out-of-bag prediction of a row uses only the trees that did not draw it and behaves like a prediction of new data; :func:`assess` on the training rows uses all trees, so its values are
    much too good: give it out-of-bag risks or new data. A forest does not extrapolate, and a prediction is not a causal effect. ``plot(what="error")`` must be flat at the right end; standard
    errors need many more trees than predictions.

    References
    ----------
    Breiman L (2001) Random forests. Machine Learning 45:5-32. Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008) Random survival forests. Annals of Applied Statistics 2:841-860.
    Ishwaran H, Gerds TA, Kogalur UB, Moore RD, Gange SJ, Lau BM (2014) Random survival forests for competing risks. Biostatistics 15:757-773.

    All references: ``sx_references("rforest")``.

    See Also
    --------
    importance, min_depth, partial_dependence, proximity, assess, cox, fg

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x": r.normal(size=200), "z": r.normal(size=200)}
    >>> data |= {"time": r.exponential(np.exp(-data["x"])), "status": r.binomial(1, 0.8, 200)}
    >>> forest = survx.rforest("Event(time, status) ~ x + z", data, ntree=100, rng=1)
    >>> forest.predict({"x": [0, 1], "z": [0, 0]}, times=[0.5, 1]).shape
    (2, 2)
    """
    given = dict(ntree=ntree, mtry=mtry, nodesize=nodesize, nodedepth=nodedepth, splitrule=splitrule, splitmethod=splitmethod, nsplit=nsplit, oblique=oblique, cause_weights=cause_weights,
                 sample=sample, class_rule=class_rule, ordinal_performance=ordinal_performance, sample_fraction=sample_fraction, honesty=honesty, honesty_fraction=honesty_fraction, bags=bags,
                 weights=weights, cluster=cluster, id=id, na_action=na_action, nimpute=nimpute, bs_prob=bs_prob, quantiles=quantiles, alpha=alpha, minprop=minprop, ntime=ntime,
                 pseudo_time=pseudo_time, pseudo_cause=pseudo_cause, threads=threads)
    seed, ntree, threads = resolve_seed(rng), count(ntree, "ntree"), count(threads, "threads")
    pseudo_cause = count(pseudo_cause, "pseudo_cause")
    if pseudo_time is not None:
        at = _numbers(pseudo_time)
        if at is None or not len(at) or not all(np.isfinite(k) and k > 0 for k in at) or len(set(at)) < len(at):
            raise InvalidInputError("pseudo_time must be one or more distinct positive times")
    d = _Data(formula, data)
    n0, y, extra, time, status, ncause, ylevels = d.mf.nrow, d.y, {}, None, None, 1, None
    cluster, id = _codes(cluster, n0, "cluster"), _codes(id, n0, "id")
    if weights is not None:
        w = _numbers(weights)
        if w is None or len(w) != n0 or not np.isfinite(w).all() or min(w) < 0 or not max(w) > 0:
            raise InvalidInputError("weights must be non-negative numbers, one per row, not all zero")
        weights = np.array(w)

    # ---- the response
    keep = np.ones(n0, dtype=bool)
    if d.unsupervised:
        family = "unsupervised"
    elif isinstance(y, Interval):
        raise InvalidInputError("rforest() does not support interval-censored outcomes; use turnbull(), parsurv() or directcif()")
    elif isinstance(y, Event):
        v = y.values
        keep = ~np.isnan(v).any(axis=1)
        v = v[keep]
        time, status = rows_first(v[:, 0]), _ew.ew(_ew.ROUND, v[:, 1]).astype(np.int32)
        if not (status > 0).any():
            raise NoEventsError("no events")
        ncause = int(status.max())
        family = "competing" if ncause > 1 else "survival"
        Y = np.column_stack([time, status, *([v[:, 2]] if v.shape[1] >= 3 else [])]).astype(np.float64)
        ytype = np.zeros(Y.shape[1], dtype=np.int32)
    elif d.multi:
        ys = [_response(k, n0) for k in y]
        if len(ys) < 2 or any(k is None for k in ys):
            raise InvalidInputError("cbind() or mixed() on the left needs at least two numeric or factor responses")
        for k in ys:
            keep &= ~row_na(k)
        family, ylevels = "multivariate", [list(k.levels) if isinstance(k, Factor) else None for k in ys]
        ytype = np.array([len(k.levels) if isinstance(k, Factor) else 0 for k in ys], dtype=np.int32)
        Y = np.column_stack([(k.codes if isinstance(k, Factor) else k)[keep] for k in ys]).astype(np.float64)
    else:
        y = _response(y, n0)
        if y is None:
            raise InvalidInputError("the response must be Event(time, status), a number, a factor, or cbind() of several responses")
        keep = ~row_na(y)
        if isinstance(y, Factor):
            y = droplevels(y.take(keep))
            if len(y.levels) < 2:
                raise InvalidInputError("the response has fewer than two classes")
            family, ylevels, ytype = "ordinal" if y.ordered and len(y.levels) > 2 else "classification", [list(y.levels)], np.array([len(y.levels)], dtype=np.int32)
            Y = y.codes.astype(np.float64).reshape(-1, 1)
        else:
            family, Y, ytype = "regression", y[keep].astype(np.float64).reshape(-1, 1), np.zeros(1, dtype=np.int32)
            if not np.isfinite(Y).all():
                raise InvalidInputError("the response has infinite values")
    ynames = d.names or [""]
    recode = lambda v, name: None if v is None else _codes(v[keep], int(np.count_nonzero(keep)), name)
    cluster, id, weights = recode(cluster, "cluster"), recode(id, "id"), None if weights is None else weights[keep]
    X, xtype, xlevels = _encode(d.mf, d.labels)
    X = X[keep]
    n, p = X.shape
    if n < 10:
        raise InvalidInputError("a forest needs at least 10 rows")
    missing = np.isnan(X)
    if missing.any() and na_action == "refuse":
        raise InvalidInputError(f"missing values in {', '.join(k for k, m in zip(d.labels, missing.any(axis=0)) if m)}; remove those rows or use na_action=\"impute\"")

    # ---- imbalance of the classes
    if family != "classification":
        if sample == "balanced":
            raise InvalidInputError(f'sample="balanced" draws the same number of rows of every class: it is for classification, not for a {NAMES[family]}')
        if class_rule != "highest" and not (family == "ordinal" and class_rule == "vote"):
            raise InvalidInputError(f'class_rule="{class_rule}" is not for a {NAMES[family]}: it is for {"ordinal forests" if class_rule == "vote" else "classification"}')
    elif class_rule == "vote":
        raise InvalidInputError('class_rule="vote" is for ordinal forests (an ordered factor with three or more levels)')
    elif sample == "balanced" and (weights is not None or cluster is not None):
        raise InvalidInputError('sample="balanced" does not take weights or cluster')
    elif sample == "balanced" and class_rule == "rfq":
        raise InvalidInputError('sample="balanced" and class_rule="rfq" both correct for the imbalance of the classes; use one of them')
    elif class_rule == "rfq":
        extra["prior"] = _ew.ew(_ew.DIV, np.array([np.count_nonzero(Y[:, 0] == k) for k in range(ytype[0])], dtype=np.float64), float(n))
    if ordinal_performance != "proportional" and family != "ordinal":
        raise InvalidInputError("ordinal_performance is for ordinal forests (an ordered factor with three or more levels)")

    # ---- pseudo-values, and the synthetic rows of an unsupervised forest
    if pseudo_time is not None:
        if family not in EVENTS:
            raise InvalidInputError("pseudo_time needs an Event() response")
        if weights is not None or id is not None or Y.shape[1] > 2:
            raise InvalidInputError("pseudo_time: the pseudo-value forest does not take weights, id or delayed entry")
        t = _numbers(pseudo_time)
        if pseudo_cause > ncause:
            raise InvalidInputError(f"no event of cause {pseudo_cause}")
        if not t or not np.isfinite(t).all() or min(t) <= 0 or len(set(t)) < len(t):
            raise InvalidInputError("pseudo_time must be one or more distinct positive times")
        t = np.unique(t)
        Y = pseudo_observations(time, status, ncause, pseudo_cause, "cuminc", t)[0]
        ynames = ["pseudo"] if len(t) == 1 else ["t = " + k for k in fmt.format_real(t, trim=True)]
        ytype, family, extra["pseudo"] = np.zeros(len(t), dtype=np.int32), "pseudo", {"time": t, "cause": pseudo_cause}
    X_fit = X
    if family == "unsupervised":
        if missing.any():
            raise InvalidInputError("an unsupervised forest needs complete covariates")
        if cluster is not None or id is not None or weights is not None:
            raise InvalidInputError("an unsupervised forest does not take weights, cluster or id")
        made = np.empty(n * p)
        check(lib.sc_rf_synthetic(n, p, rows_first(X), xtype, 0, seed, made), "random forest")
        X_fit, Y, ytype = np.vstack([X, made.reshape(n, p)]), np.repeat([0.0, 1.0], n).reshape(-1, 1), np.array([2], dtype=np.int32)
        extra |= {"train_X": X_fit, "synthetic_Y": Y}

    # ---- settings
    if id is not None and family not in EVENTS:
        raise InvalidInputError("id is used for time-varying covariates of an Event() response")
    kind = {"unsupervised": "classification", "pseudo": "multivariate" if Y.shape[1] > 1 else "regression", "ordinal": "regression"}.get(family, family)
    rules = (("covariance",) if kind == "multivariate" and not ytype.any() else ()) + RULES_OF[kind]
    splitrule = rules[0] if splitrule is None else splitrule
    if not isinstance(splitrule, str) or splitrule not in rules:
        raise (InvalidInputError if isinstance(splitrule, str) else InvalidTypeError)(f"splitrule of a {NAMES[family]} must be one of: {', '.join(rules)}")
    if splitmethod == "oblique" and (xtype >= 2).any():
        raise InvalidInputError(f"splitmethod=\"oblique\" combines covariates linearly, so nominal factors ({', '.join(k for k, t in zip(d.labels, xtype) if t >= 2)}) cannot be used; code them as "
                                'indicators or use splitmethod="axis"')
    if mtry is None:
        mtry = (p + 2) // 3 if family in ("regression", "multivariate", "pseudo") else int(_ew.ew(_ew.CEILING, _ew.ew(_ew.SQRT, float(p))))
        mtry = max(mtry, min(2, p)) if splitmethod == "oblique" else mtry                     # a combination needs two
    mtry = count(mtry, "mtry")
    if mtry > p:
        raise InvalidInputError(f"mtry cannot exceed the number of covariates ({p})")
    if splitmethod == "oblique" and mtry < 2:
        raise InvalidInputError('splitmethod="oblique" combines covariates, so mtry must be at least 2')
    if nodesize is None:
        nodesize = {"survival": 15, "competing": 15, "classification": 1 if sample in ("bootstrap", "balanced") else 10, "unsupervised": 3}.get(family, 5)
    oblique = count(oblique, "oblique", 2, True) or max(2, min(mtry, p))
    bags = count(bags, "bags")
    if bags > 1 and ntree % bags:
        raise InvalidInputError("ntree must be a multiple of bags")
    ntime, cause_w = count(ntime, "ntime", 2, True), None
    if family == "competing":
        cause_w = [1.0] * ncause if cause_weights is None else _numbers(cause_weights)
        if not cause_w or len(cause_w) != ncause or not np.isfinite(cause_w).all() or min(cause_w) < 0 or not max(cause_w) > 0:
            raise InvalidInputError(f"cause_weights must be {ncause} non-negative numbers, one per cause, not all zero")
        cause_w = np.array(cause_w)
    elif cause_weights is not None:
        raise InvalidInputError("cause_weights is for competing risks")
    s = dict(ntree=ntree, mtry=mtry, nodesize=count(nodesize, "nodesize"), minevent=0, nodedepth=count(nodedepth, "nodedepth", 1, True) or -1, nsplit=count(nsplit, "nsplit", 0),
             splitmethod=splitmethod, oblique=oblique, sample=sample, sample_fraction=share((1.0 if sample == "bootstrap" else 0.632) if sample_fraction is None else sample_fraction, "sample_fraction"), honesty=bool(honesty),
             honesty_fraction=share(honesty_fraction, "honesty_fraction"), bags=bags, alpha=share(alpha, "alpha"), minprop=share(minprop, "minprop", 0.5), threads=threads, seed=seed, rng="core",
             na_action=na_action, variance="littlebags" if bags > 1 else "infjack", class_rule=class_rule, ordinal_performance=ordinal_performance)
    probs = None
    if splitrule == "bs.gradient":
        probs = [share(bs_prob, "bs_prob")]
    if splitrule == "quantile":
        probs, kind = sorted(_numbers(quantiles)), "moment"
    s |= {"probs": probs, "cause_weights": cause_w}
    o, Y_fit = options(s, ncause, probs), Y
    if family == "ordinal":                                         # the borders of the classes are chosen first (Hornung 2020)
        extra["ordinal"] = _ordinal_sets(X, xtype, Y[:, 0].astype(int), int(ytype[0]), o, cluster, weights, threads, seed, ordinal_performance == "equal")
        Y_fit, ytype_fit = extra["ordinal"]["score"][Y[:, 0].astype(int)].reshape(-1, 1), np.zeros(1, dtype=np.int32)
    else:
        ytype_fit = ytype

    def forest(X):
        trees, inbag = grow(FAMILIES[kind], RULES[splitrule], X, xtype, Y_fit, ytype_fit, ntree, *o, id, cluster, weights, cause_w, threads, seed)
        return trees, inbag, drop_down(trees, ntree, X, xtype, threads)
    trees, inbag, leaf = forest(X_fit)
    if missing.any():                                               # the cells filled by one forest are used to grow the next (Ishwaran et al. 2008, sec. 8)
        cells, filled = rows_first(missing, np.int32), X_fit
        for _ in range(count(nimpute, "nimpute")):
            out = np.empty(n * p)
            check(lib.sc_rf_impute(ntree, *(trees[k] for k in TREE), n, p, rows_first(X_fit), xtype, cells, leaf, inbag, int(s["honesty"]), threads, out), "random forest")
            filled = out.reshape(n, p)
            trees, inbag, leaf = forest(filled)
        extra |= {"imputed": filled, "missing": missing}

    grid = utimes = ucount = np.empty(0)
    if family in EVENTS:
        utimes, ucount = np.unique(time, return_counts=True)
        grid = np.unique(time[status > 0])
        if ntime is not None and len(grid) > ntime:
            grid = np.unique(_core.quantile(grid, _ew.ew(_ew.DIV, np.arange(1.0, ntime + 1), float(ntime)), 1))
    fit = dict(model_call=_call_text("rforest", formula, given, dict(ntree=500, mtry=None, nodesize=None, nodedepth=None, splitrule=None, splitmethod="axis", nsplit=10, oblique=None,
                                     cause_weights=None, sample="subsample", class_rule="highest", ordinal_performance="proportional", sample_fraction=None, honesty=False, honesty_fraction=0.5,
                                     bags=1, weights=None, cluster=None, id=None, na_action="refuse", nimpute=2, bs_prob=0.9, quantiles=(0.1, 0.5, 0.9), alpha=0.05, minprop=0.1, ntime=150,
                                     pseudo_time=None, pseudo_cause=1, threads=1)),
               _record=Record("rforest", {"formula": formula, **given, "rng": None}, removed=n0 - n, seed=seed, seed_from="generator" if isinstance(rng, np.random.Generator) else "user"),
               _call=(rforest, d.formula, {**given, "rng": seed}), _data=data, terms=d.terms, _rhs=d.covariates, family=family, splitrule=splitrule, X=X, xtype=xtype, xlevels=xlevels, covariates=d.labels, Y=Y,
               ytype=ytype_fit, ylevels=ylevels, ynames=ynames, time=time, status=status, weights=weights, cluster=cluster, id=id, n=2 * n if family == "unsupervised" else n, ncause=ncause,
               trees=trees, ntree=ntree, inbag=inbag, leaf=leaf, grid=grid, utimes=utimes, ucount=ucount.astype(np.float64), settings=s, extra=extra)
    f = SurvXForest(**fit)
    if family == "unsupervised":
        return f
    oob = average(f, main_values(f), leaf, n, True)[0]
    error = error_value(f, oob)
    if family == "ordinal":                                         # also the share of rows whose class is missed
        hat = _ordinal_class(oob[:, 0], extra["ordinal"]["border"]) if class_rule != "vote" else None
        if hat is None:
            at = {k: i for i, k in enumerate(ylevels[0])}
            hat = np.array([at.get(k, -1) for k in f.predict(type="class")])
        ok = hat >= 0
        error = NamedVector([*error.values, _ew.ew(_ew.DIV, float(np.count_nonzero(hat[ok] != Y[ok, 0])), float(np.count_nonzero(ok))) if ok.any() else NAN], [*error.names, "misclassification"])
    return SurvXForest(**fit, oob=oob, error=error)
