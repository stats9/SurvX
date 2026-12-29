"""forest_tree() and representative_tree(): one tree of a forest as a table and a figure (r/R/zzh-forest-tree.R). Counts, estimates and distances come from the core (sc_rf_tree_table,
sc_rf_leaf_values, sc_rf_tree_distance); this module decodes the stored splits and lays the table out."""

import numpy as np

from . import _core, _ew
from . import _format as fmt
from ._args import _numbers, public
from ._errors import InvalidInputError, check, warn
from ._lib import lib
from ._plot._figure import figure
from ._result import Generics
from .forest_tools import _forest, median_time
from .results import Table
from .rforest import EVENTS, NAMES, average, count, decide, drop_down, error_value, main_values, node_values, tree_args

KINDS = ("survival", "competing", "regression", "classification")
DISTANCES = {"wsv": (4, "weighted splitting-variable distance"), "d0": (0, "splitting-variable distance (d0)"), "d1": (1, "co-membership distance (d1)"),
             "d2": (2, "prediction distance (d2)"), "d1w": (3, "weighted co-membership distance")}
HEAD = ("node", "parent", "depth", "leaf", "variable", "split", "cut", "left", "right", "gain", "miss_left", "branch")


def _short(x, digits=4):
    """format(signif(x, digits), trim = TRUE): every number with the same decimals."""
    return fmt.format_real(_ew.ew(_ew.SIGNIF, np.atleast_1d(np.asarray(x, dtype=float)), digits), trim=True)


class SurvXTree(Table, Generics):
    """The result of :func:`forest_tree`: one row per node, root first, with node, parent, depth, leaf, variable, split, cut, left, right, gain, miss_left, branch, n, events, events_cause (competing
    risks) and the estimate of the terminal nodes (``estimate`` or ``prob.<class>``). ``attrs["info"]`` says what the tree is, ``attrs["curves"]`` holds the estimates over time."""
    _r_class = "SurvXTree"

    def _method_keys(self):
        return ["breiman2001", "ishwaran2008", *(["ishwaran2014"] if self.attrs["info"]["family"] == "competing" else [])]

    def to_frame(self, what="nodes"):
        """The nodes as a pandas data frame, or with ``what="curves"`` the estimate of every terminal node over time (node, time, value)."""
        if not isinstance(what, str) or what not in ("nodes", "curves"):
            raise InvalidInputError('what must be "nodes" or "curves"')
        if what == "nodes":
            return Table(self.to_dict()).to_frame()
        if self.attrs["curves"] is None:
            raise InvalidInputError("this tree has no curves: they exist for survival and competing-risks forests")
        return self.attrs["curves"].to_frame()

    def _shown(self):
        i, leaf = self.attrs["info"], self["leaf"]
        head = [f"Tree {i['tree']} of {i['ntree']} of a {NAMES[i['family']]}: {len(self)} nodes, {np.count_nonzero(leaf)} terminal, depth {self['depth'].max()}",
                f"Estimate: {i['what']}" + (f" at time {', '.join(fmt.format_real(i['times'], trim=True))}" if i["times"] is not None else "")]
        names, cells = ["node", "parent", "depth", "branch", "split", "n", *(k for k in self.names if k not in HEAD and k != "n")], []
        for k in names:
            v = self[k]
            if k in ("branch", "split"):
                v = np.array([("" if k == "branch" else "(terminal)") if t is None else t for t in v], dtype=object)
            elif k == "parent":
                v = np.array(["" if p == 0 else str(p) for p in v], dtype=object)
            elif v.dtype.kind == "f":
                ok = np.isfinite(v)
                text = np.full(len(v), "", dtype=object)
                text[ok] = fmt.format_real(_ew.ew(_ew.SIGNIF, v[ok], 4))
                v = text
            cells.append(v)
        return [*head, fmt.print_frame(names, cells, [""] * len(self))]

    def __repr__(self):
        return "\n".join(self._shown())

    @figure(omit=("xlab", "ylab", "xscale", "yscale", "xticks", "yticks", "xlim", "ylim", "marker", "lty"))
    def plot(self, d, max_depth=None, time=None, hide=None):
        """The tree from left to right: the covariate of every split, its condition on the branches (their width follows the share of the rows), and for every terminal node its estimate over time.

        Parameters
        ----------
        max_depth : int or None
            Draw down to this depth; a deeper subtree is replaced by a box that names the number of its terminal nodes. None: the whole tree.
        time : float or None
            One of the times of the table, for the colour and the dotted line; None: the first.
        hide : str or list of str, or None
            Parts that are left out: "branches", "branch labels", "nodes", "node labels", "counts", "terminal nodes", "estimate colour", "curves", "time marker", "terminal labels", "legend".

        Returns
        -------
        FigureResult
        """
        from ._plot._trees import draw_tree
        return draw_tree(d, self, None if max_depth is None else count(max_depth, "max_depth", 0), time, hide)


class SurvXRepTree(SurvXTree):
    """The result of :func:`representative_tree`: the table of :func:`forest_tree` of the chosen tree; ``attrs["representative"]`` holds the distances and the out-of-bag errors."""
    _r_class = "SurvXRepTree"

    def _method_keys(self):
        return ["banerjee2012", *(["laabs2024"] if self.attrs["representative"]["distance"] in ("wsv", "d1w") else []), *super()._method_keys()]

    def __repr__(self):
        r, i = self.attrs["representative"], self.attrs["info"]
        one = lambda v: _short(v)[0]
        m = r["mean_distance"]
        out = [f"Representative tree: tree {r['tree']} of {i['ntree']}", f"Distance: {r['distance_name']}" + (f", on {r['rows']} rows" if r["distance"] in ("d1", "d2", "d1w") else ""),
               f"Mean distance to the other trees: {one(m[r['tree'] - 1])}; median over all trees {one(r['median_distance'])}; smallest {one(_core.reduce(_core.MIN, m, True))}, "
               f"largest {one(_core.reduce(_core.MAX, m, True))}"]
        out += [f"Out-of-bag {k}: this tree {one(v)}, forest {one(r['error_forest'][k])}" for k, v in zip(r["error_tree"].names, r["error_tree"].values)]
        return "\n".join([*out, "", *self._shown()])


def _one_tree(f, b):
    """Tree b (0-based) as a forest of one tree; its offsets into coefficients and level sets stay absolute."""
    start = f.trees["tree_start"]
    i = slice(int(start[b]), int(start[b + 1]))
    own = {k: f.trees[k][i].copy() for k in ("var", "left", "right", "coef_start", "coef_n", "level_start", "cut", "miss", "gain")}
    return f._with(trees={**f.trees, **own, "tree_start": np.array([0, i.stop - i.start], dtype=np.int32)}, ntree=1, leaf=f.leaf.reshape(f.n, f.ntree)[:, b].copy(),
                   inbag=f.inbag.reshape(f.ntree, f.n)[b].copy())


def _splits(f):
    """The conditions of the splits of a one-tree forest."""
    t, names = f.trees, f.covariates
    var, n = t["var"], len(t["var"])
    text = lambda: np.full(n, None, dtype=object)
    variable, cut, left, right = text(), np.full(n, np.nan), text(), text()
    plain = np.flatnonzero((var >= 0) & (f.xtype[np.maximum(var, 0)] < 2))
    if len(plain):
        for h, c in zip(plain, _short(t["cut"][plain])):
            name = names[var[h]]
            variable[h], cut[h], left[h], right[h] = name, t["cut"][h], f"{name} <= {c}", f"{name} > {c}"
    for h in np.flatnonzero((var >= 0) & (f.xtype[np.maximum(var, 0)] >= 2)):
        name = names[var[h]]
        lv = f.xlevels[name]["levels"]
        goes = [(int(t["level_bits"][t["level_start"][h] + k // 32]) >> (k % 32)) & 1 for k in range(len(lv))]
        variable[h] = name
        left[h], right[h] = (f"{name} in {{{', '.join(v for v, g in zip(lv, goes) if g == side)}}}" for side in (1, 0))
    for h in np.flatnonzero(var == -2):
        s = slice(int(t["coef_start"][h]), int(t["coef_start"][h] + t["coef_n"][h]))
        line = " + ".join(f"{v} * {names[j]}" for v, j in zip(_short(t["coef_val"][s]), t["coef_var"][s]))
        c = _short(t["cut"][h])[0]
        variable[h], cut[h], left[h], right[h] = "linear combination", t["cut"][h], f"{line} <= {c}", f"{line} > {c}"
    branch, inner = text(), np.flatnonzero(var != -1)
    branch[t["left"][inner]], branch[t["right"][inner]] = left[inner], right[inner]
    return variable, left, cut, branch


def _asked(f, name, times, cause):
    """The checked times and cause; None and None for numbers and classes."""
    if f.family not in EVENTS:
        if cause is not None:
            raise InvalidInputError("cause applies to competing-risks forests only")
        if times is not None:
            raise InvalidInputError("times applies to survival and competing-risks forests only")
        return None, None
    if f.family == "survival":
        if cause is not None and _numbers(cause) != [1.0]:
            raise InvalidInputError("the forest has one event type: cause must be 1")
        cause = 1
    else:
        cause = 1 if cause is None else count(cause, "cause")
        if cause > f.ncause:
            raise InvalidInputError(f"cause must be between 1 and {f.ncause}")
    t = [median_time(f)] if times is None else _numbers(times)
    if not t or not np.isfinite(t).all() or min(t) < 0:
        raise InvalidInputError("times must be finite, non-negative numbers")
    return np.unique(t), cause


@public()
def forest_tree(object, tree=1, times=None, cause=None):
    """One tree of a random forest as a table and a figure.

    Lists the nodes of one tree of a forest of :func:`rforest`: the split of every node, the number of rows and of events that reach it and, for a terminal node, its estimate: the Kaplan-Meier
    survival, the Aalen-Johansen cumulative incidence of one cause, the mean, or the class proportions of the rows that estimate the node.

    Use it to read what one tree does. One tree is a poor summary of a forest and changes from tree to tree: for the forest as a whole see :func:`importance`, :func:`min_depth` and
    :func:`partial_dependence`. For a single tree grown on all rows give ``ntree=1, sample="none"``.

    Parameters
    ----------
    object : SurvXForest
        A survival, competing-risks, regression or classification forest.
    tree : int
        The number of the tree, 1 to the number of trees.
    times : array-like or None
        Survival and competing risks: the times of the estimates; None: the median event time. Several times give one column ``estimate.<time>`` each.
    cause : int or None
        Competing risks: the cause of the estimate and of the column events_cause; None: 1.

    Returns
    -------
    SurvXTree
        One row per node; node 1 is the root and the parent of the root is 0. With ``plot(max_depth, time, hide)`` and ``to_frame(what)``.

    Notes
    -----
    A row goes left when it meets the condition in ``split``. ``n`` counts the in-bag rows with their repeats (with honesty the rows of the estimation sample), so ``n`` of the root is not the number
    of subjects unless the forest was grown with ``sample="none"``. The estimates describe the rows of the node; the forest predicts by averaging over all of its trees.

    References
    ----------
    Breiman L (2001) Random forests. Machine Learning 45:5-32. Ishwaran H, Kogalur UB, Blackstone EH, Lauer MS (2008) Random survival forests. Annals of Applied Statistics 2:841-860.

    All references: ``sx_references("forest_tree")``.

    See Also
    --------
    rforest, representative_tree, importance

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x": r.normal(size=200)}
    >>> data["y"] = data["x"] + r.normal(size=200)
    >>> t = survx.forest_tree(survx.rforest("y ~ x", data, ntree=50, nodesize=50, rng=1), 2)
    >>> str(t["variable"][0])
    'x'
    """
    f, b = _forest(object, "forest_tree"), count(tree, "tree")
    if f.family not in KINDS:
        raise InvalidInputError(f"forest_tree() describes the trees of survival, competing-risks, regression and classification forests; the nodes of a {NAMES[f.family]} carry no estimate that it can "
                                'tabulate (use predict(type="leaf") for the terminal nodes)')
    if b > f.ntree:
        raise InvalidInputError(f"tree must be between 1 and {f.ntree} (the number of trees of the forest)")
    times, cause = _asked(f, "forest_tree", times, cause)
    one, surv = _one_tree(f, b - 1), f.family in EVENTS
    t, code, honest = one.trees, one.inbag, bool(f.settings["honesty"])
    n = len(t["var"])
    w = np.where(code < 0 if honest else code > 0, np.abs(code), 0).astype(np.float64)
    parent, depth, rows, every, own = np.empty(n, dtype=np.int32), np.empty(n, dtype=np.int32), np.empty(n), np.empty(n), np.empty(n)
    check(lib.sc_rf_tree_table(*tree_args(one), 0, f.n, one.leaf, w, f.status if surv else None, cause or 1, parent, depth, rows, every, own), "the tree table")
    variable, split, cut, branch = _splits(one)
    leaf = t["var"] == -1
    out = {"node": np.arange(1, n + 1), "parent": parent + 1, "depth": depth, "leaf": leaf, "variable": variable, "split": split, "cut": cut, "left": np.maximum(t["left"] + 1, 0),
           "right": np.maximum(t["right"] + 1, 0), "gain": np.where(leaf, np.nan, t["gain"]), "miss_left": np.where(leaf, np.nan, t["miss"]), "branch": branch, "n": rows}
    curves = None
    if surv:
        out["events"] = every
        if f.family == "competing":
            out["events_cause"] = own
        grid = np.unique(np.r_[f.grid, times])
        v = node_values(one, 1 if f.family == "survival" else 2, grid)
        M = v.value.reshape(-1, v.d)[:, (0 if f.family == "survival" else (cause - 1) * len(grid)) + np.arange(len(grid))]
        what = "survival probability" if f.family == "survival" else f"cumulative incidence of cause {cause}"
        names = ["estimate"] if len(times) == 1 else ["estimate." + k for k in fmt.format_real(times, trim=True)]
        out |= {k: M[:, j].copy() for k, j in zip(names, np.searchsorted(grid, times))}
        ends = np.flatnonzero(leaf & ~np.isnan(M[:, 0]))
        curves = Table({"node": np.repeat(ends + 1, len(grid)), "time": np.tile(grid, len(ends)), "value": M[ends].reshape(-1)})
    else:
        v = node_values(one, 6)
        M = v.value.reshape(-1, v.d)
        if f.family == "regression":
            out["estimate"], what = M[:, 0].copy(), f"mean of {f.ynames[0]}"
        else:
            out |= {f"prob.{k}": M[:, j].copy() for j, k in enumerate(f.ylevels[0])}
            what = f"class proportions of {f.ynames[0]}"
    info = dict(family=f.family, tree=b, ntree=f.ntree, times=times, cause=cause if f.family == "competing" else None, what=what, honest=honest, splitrule=f.splitrule)
    return SurvXTree(out, {"info": info, "curves": curves})


@public(distance=tuple(DISTANCES))
def representative_tree(object, distance="wsv", times=None, cause=None, newdata=None, matrix=False):
    """The representative tree of a random forest.

    Chooses the tree with the smallest mean distance to all other trees of a forest and returns it as the table of :func:`forest_tree` with a report. Use it when you want one tree that shows how the
    forest uses the covariates; the report says how much prediction is lost by that tree alone.

    Parameters
    ----------
    object : SurvXForest
        A survival, competing-risks, regression or classification forest with at least 2 trees.
    distance : {"wsv", "d0", "d1", "d2", "d1w"}
        "wsv": squared differences of the usage scores of the covariates, which weight a split by its depth (Laabs et al. 2024); "d0": share of the covariates that one tree splits on and the other
        does not; "d1": share of the pairs of rows that are together in one tree and apart in the other; "d2": mean squared difference of the predictions (all Banerjee et al. 2012); "d1w": "d1" times
        "d0".
    times : array-like or None
        Survival and competing risks: the times of the predictions of "d2" and of the estimates of the table; None: the median event time.
    cause : int or None
        Competing risks: the cause of the predictions and estimates; None: 1.
    newdata : data frame or dict of columns, or None
        The rows on which "d1", "d1w" and "d2" are computed; None: the rows of the forest.
    matrix : bool
        Keep the distances of all pairs of trees in the report.

    Returns
    -------
    SurvXRepTree
        The table of :func:`forest_tree`; ``attrs["representative"]`` holds tree, distance, mean_distance (of every tree), median_distance, rows, error_tree and error_forest (out-of-bag errors), and dist.

    Notes
    -----
    The distances have no common scale: compare the mean distance of the chosen tree with the median over all trees. "wsv", "d0" and "d1" choose a tree that is typical in how it splits; if the
    predictions of the tree are to follow those of the forest, use "d2". An oblique split counts every covariate of its combination, and for competing risks "d2" compares cumulative incidences; both
    are extensions of the sources.

    References
    ----------
    Banerjee M, Ding Y, Noone AM (2012) Identifying representative trees from ensembles. Statistics in Medicine 31:1601-1616. Laabs BH, Westenberger A, Koenig IR (2024) Identification of
    representative trees in random forests based on a new tree-based distance measure. Advances in Data Analysis and Classification 18:363-380.

    All references: ``sx_references("representative_tree")``.

    See Also
    --------
    forest_tree, rforest, importance

    Examples
    --------
    >>> import numpy as np, survx
    >>> r = np.random.default_rng(1)
    >>> data = {"x": r.normal(size=200), "z": r.normal(size=200)}
    >>> data["y"] = data["x"] + r.normal(size=200)
    >>> t = survx.representative_tree(survx.rforest("y ~ x + z", data, ntree=50, nodesize=30, rng=1))
    >>> sorted(t.attrs["representative"])[:2]
    ['cause', 'dist']
    """
    f = _forest(object, "representative_tree")
    if f.family not in KINDS:
        raise InvalidInputError(f"representative_tree() works on survival, competing-risks, regression and classification forests; the trees of a {NAMES[f.family]} have no node summary that its "
                                "distances compare")
    if f.ntree < 2:
        raise InvalidInputError("a representative tree needs a forest of at least 2 trees")
    times, cause = _asked(f, "representative_tree", times, cause)
    (type, name), leaf, m = DISTANCES[distance], f.leaf, f.n
    if newdata is not None:
        if distance in ("wsv", "d0"):
            warn(f'newdata is not used by the distance "{distance}", which compares the splits only')
        X = f._new_x(newdata)
        leaf, m = drop_down(f.trees, f.ntree, X, f.xtype, f.settings["threads"]), len(X)
    if type in (1, 3) and m < 2:
        raise InvalidInputError(f'the distance "{distance}" needs at least 2 rows')
    pred, d = None, 1
    if type == 2:
        if f.family in EVENTS:
            v = node_values(f, 1 if f.family == "survival" else 2, times)
            v = v if f.family == "survival" else v.columns((cause - 1) * len(times) + np.arange(len(times)))
        else:
            v = node_values(f, 6)
        d, pred = v.d, average(f, v, leaf, m, False, True)[1]
    dist, mean, best = np.empty(f.ntree * f.ntree), np.empty(f.ntree), np.zeros(1, dtype=np.int32)
    check(lib.sc_rf_tree_distance(*tree_args(f), type, f.X.shape[1], m, leaf if type in (1, 3) else None, m, d, pred, f.settings["threads"], dist), "the distances between trees")
    check(lib.sc_rf_representative(f.ntree, dist, mean, best), "the representative tree")
    b = int(best[0]) + 1
    out, one = forest_tree(f, b, times=times, cause=cause if f.family == "competing" else None), _one_tree(f, b - 1)
    est = main_values(one)
    if f.family == "classification":
        est.value = decide(f, est.value)
    error = error_value(f, average(one, est, one.leaf, f.n, True)[0])
    rep = dict(tree=b, distance=distance, distance_name=name, mean_distance=mean, median_distance=float(_core.quantile(mean[~np.isnan(mean)], [0.5])[0]), rows=m, times=times,
               cause=cause if f.family == "competing" else None, error_tree=error, error_forest=f.error, dist=dist.reshape(f.ntree, f.ntree) if matrix else None)
    return SurvXRepTree(out.to_dict(), {**out.attrs, "representative": rep})
