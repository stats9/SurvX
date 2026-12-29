"""roc_compare() and roc_multiclass() (r/R/zzg-rocx.R)."""
from itertools import combinations

import numpy as np

from . import _core, _ew, _render, _roc
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._lib import lib
from ._plot._figure import figure
from ._result import Result
from ._rng import resolve_seed
from ._rvalues import as_column, as_factor, column_names, droplevels, is_data
from ._settings import Record
from ._sources import column
from ._validate import whole
from .methods import upper_quantile
from .metrics import _design, _level
from .results import Table
from .roc import SurvXROC, panel, square


def replicates(B):
    """The number of random samples of these functions: 0 for none."""
    B = whole(B, "B", 0)
    if 0 < B < 100:
        raise InvalidInputError("B must be 0 or a whole number >= 100")
    return B


def _origin(rng):
    return "generator" if isinstance(rng, np.random.Generator) else "user"


@public()
def roc_compare(a, b, paired=None, level=0.95, B=2000, rng=None):
    """Compare two ROC analyses.

    Difference of the areas under two curves of separate calls of :func:`roc_curve`, with the test of equal areas and, for binary outcomes, the permutation test of equal
    curves.

    Use it when the curves come from different samples (two studies, centres or groups of subjects) or from two analyses of the same subjects.

    Use something else when the markers are in one data set: give them together to ``roc_curve({"a": ..., "b": ...})``, which compares them directly.

    Parameters
    ----------
    a, b : SurvXROC
        Results of :func:`roc_curve` with one predictor each.
    paired : bool, optional
        True: the same subjects in the same order; False: independent samples; None: True when both binary outcomes are identical. Two time-dependent analyses are taken
        as independent, with a warning when their numbers of subjects and events agree.
    level : float
        Confidence level.
    B : int
        Number of permutations of the Venkatraman test (at least 100); 0 leaves the test out.
    rng : int or numpy.random.Generator
        Required for the test of a binary outcome with ``B > 0``. A whole number gives the numbers of R with ``rng = "core"`` and that seed.

    Returns
    -------
    Table
        ``time``, ``auc1``, ``auc2``, ``diff``, ``se``, ``lower``, ``upper``, ``p``, and for binary outcomes ``venkatraman`` and ``venkatraman_p``.

    Notes
    -----
    For independent samples the variance of the difference is the sum of the two variances; for paired analyses of a binary outcome that of DeLong, DeLong and
    Clarke-Pearson (1988) with the covariance of the areas. Time-dependent analyses are compared at their common times, for independent samples only. The Venkatraman test
    compares the whole curves and can reject when two areas are equal and the curves cross.

    References
    ----------
    DeLong ER, DeLong DM, Clarke-Pearson DL (1988) Biometrics 44:837-845.

    Venkatraman ES, Begg CB (1996) Biometrika 83:835-848. Venkatraman ES (2000) Biometrics 56:1134-1138.

    All references: ``sx_references("roc_compare")``.

    See Also
    --------
    roc_curve

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(1)
    >>> y1, y2 = g.integers(0, 2, 100), g.integers(0, 2, 120)
    >>> a = survx.roc_curve(g.normal(y1), outcome=y1, cutoff=None)
    >>> b = survx.roc_curve(g.normal(0.5 * y2), outcome=y2, cutoff=None)
    >>> survx.roc_compare(a, b, B=200, rng=1).to_frame()[["diff", "p"]].shape
    (1, 2)
    """
    for v in (a, b):
        if not isinstance(v, SurvXROC):
            raise InvalidTypeError("a and b must be results of roc_curve()")
    if len(a.labels) != 1 or len(b.labels) != 1:
        raise InvalidInputError("each analysis must have one predictor; several predictors of the same subjects are compared by roc_curve() itself")
    level, B, binary = _level(level), replicates(B), a.kind == "binary"
    if paired is not None and not isinstance(paired, (bool, np.bool_)):
        raise InvalidTypeError("paired must be True, False or None")
    if a.kind != b.kind:
        raise InvalidInputError(f"the two analyses are of different kinds ({a.kind} and {b.kind})")
    if binary and (a.smooth or b.smooth):
        raise InvalidInputError('smoothed curves are not compared; use smooth = "none"')
    same = binary and np.array_equal(a.data["y"], b.data["y"])
    if paired is None:
        paired = same
        if not binary and a.n == b.n and np.array_equal(a.times, b.times) and np.array_equal(a.events, b.events):
            warn("roc_compare(): both analyses have the same number of subjects and of events at every time. If they are of the same subjects, give both predictors to one call of "
                 "roc_curve(), which uses their correlation; here the samples are taken as independent (paired = FALSE states this and gives no warning)")
    designed = binary and any(v.data[k] is not None for v in (a, b) for k in ("weights", "cluster"))
    if paired:
        if not binary:
            raise InvalidInputError("paired time-dependent analyses: give both predictors to one call of roc_curve()")
        if not same:
            raise InvalidInputError("paired = TRUE needs the same outcomes of the same subjects in both analyses")
        if designed:
            raise InvalidInputError("paired comparison of weighted or clustered analyses: give both predictors to one call of roc_curve()")
        r = _roc.binary(a.data["y"], np.column_stack([a.data["x"][:, 0], b.data["x"][:, 0]]))
        _, t = _roc.area_tables(r.auc, r.cov, ["a", "b"], np.array([np.nan]), level)
        out = {"time": np.array([np.nan]), "auc1": r.auc[:1].copy(), "auc2": r.auc[1:].copy(), **{k: t[k] for k in ("diff", "se", "lower", "upper", "p")}}
    else:
        times = np.array([np.nan]) if binary else np.intersect1d(a.times, b.times)
        if not len(times):
            raise InvalidInputError("the two analyses have no time in common")
        i, j = (np.zeros(1, dtype=int) if binary else np.searchsorted(v.times, times) for v in (a, b))
        A, C, S, T = a.auc["auc"][i], b.auc["auc"][j], a.auc["se"][i], b.auc["se"][j]
        diff = np.asarray(_ew.ew(_ew.SUB, A, C))
        se = np.asarray(_ew.ew(_ew.SQRT, _ew.ew(_ew.ADD, _ew.ew(_ew.MUL, S, S), _ew.ew(_ew.MUL, T, T))))
        if np.isnan(se).all():
            raise InvalidInputError('the analyses have no standard errors (roc_curve(interval = "if" or "bootstrap"))')
        half = _ew.ew(_ew.MUL, se, upper_quantile(level))
        out = {"time": times, "auc1": A, "auc2": C, "diff": diff, "se": se, "lower": _ew.ew(_ew.SUB, diff, half), "upper": _ew.ew(_ew.ADD, diff, half), "p": _roc._p_values(diff, se)}
    seed = None
    if binary and B > 0:
        if designed:
            warn("roc_compare(): the Venkatraman test has no weighted or clustered form and is left out")
        else:
            seed = resolve_seed(rng)
            q = _roc.venkatraman(a.data["y"], a.data["x"][:, 0], b.data["y"], b.data["x"][:, 0], paired, B, seed)
            out["venkatraman"], out["venkatraman_p"] = (np.array([k]) for k in q)
    return Table(out, record=Record("roc_compare", {"a": a.model_call, "b": b.model_call, "paired": paired, "level": level, "B": B, "rng": None}, seed=seed,
                                    seed_from=None if seed is None else _origin(rng)))


# ---------------------------------------------------------------------------------------------- more than two classes
def _mann_whitney(y, P, weights, classes):
    """The matrix A(i | j) of Hand and Till (2001) and their M; None where a class has no subject."""
    a, M = np.empty(classes * classes), np.empty(1)
    rc = lib.sc_roc_multiclass(len(y), classes, y, P.shape[1], P, weights, a, M)
    if rc == -3:
        return None
    check(rc, "multiclass AUC")
    return a.reshape(classes, classes), float(M[0])


class SurvXMultiROC(Result):
    """The result of :func:`roc_multiclass`. Attributes: ``auc`` (Hand and Till's M with standard error and interval), ``pairs`` (one row for every pair of classes),
    ``curves``, ``classes``, ``counts``, ``type`` ("probabilities" or "marker"), ``level``, ``B``, ``notes``, ``settings`` and ``model_call``."""
    _r_class = "SurvXMultiROC"
    _slots = ("settings", "model_call", "classes", "counts", "type", "pairs", "auc", "curves", "level", "B", "notes")

    def _undefined_text(self, generic):
        return f"{generic}() is not defined for the result of roc_multiclass(), which is a description of several classes and not a regression model; use summary(), to_frame() and plot()"

    def _method_keys(self):
        return ["hand_till2001", *(["efron1993"] if self.B else [])]

    def __repr__(self):
        a, p, num = self.auc, self.pairs, _render.num
        value, low, high = (num(a[k])[0] for k in ("auc", "lower", "upper"))
        return "\n".join([
            f"Multiclass AUC (Hand & Till 2001): {sum(self.counts)} subjects, {len(self.classes)} classes ({', '.join(f'{k}: {n}' for k, n in zip(self.classes, self.counts))})",
            f"  input: {'one marker for ordered classes' if self.type == 'marker' else 'probabilities of the classes'}", "",
            f"M = {value}" + (f" ({_render.pct(self.level)} CI {low} to {high})" if np.isfinite(a["lower"][0]) else ""), "", "Pairs of classes:",
            *_render.table_lines({"class1": p["class1"], "class2": p["class2"], "A(1|2)": num(p["a12"]), "A(2|1)": num(p["a21"]), "A": num(p["auc"])}),
            *(["", *(f"Note: {k}" for k in self.notes)] if self.notes else [])])

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    @public(what=("pairs", "auc", "curves"))
    def to_frame(self, what="pairs"):
        """The table of the pairs of classes, of M, or of the points of the curves, as a pandas data frame."""
        return getattr(self, what).to_frame()

    @figure(omit=("shade", "alpha", "interval"))
    def plot(self, d, grid=False):
        """The ROC curves of the pairs of classes.

        Parameters
        ----------
        reference : bool
            The line of no separation.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        c, p = self.curves, self.pairs
        value = {f"{i} vs {j}": v for a, b, k in (("class1", "class2", "a12"), ("class2", "class1", "a21")) for i, j, v in zip(p[a], p[b], p[k])}
        pairs = list(dict.fromkeys(c["pair"]))
        d.series([f"{k} (A {_render.num(value[k])[0]})" for k in pairs])
        ax, fpr = panel(d, grid), np.asarray(_ew.ew(_ew.COMPLEMENT, c["specificity"]))
        d.reference_line(ax)
        for i, k in enumerate(pairs):
            here = c["pair"] == k
            d.line(ax, i, fpr[here], c["sensitivity"][here])
        square(ax)
        d.texts(title="ROC curves of the pairs of classes", subtitle=f"Hand & Till; M = {_render.num(self.auc['auc'])[0]}", xlab="1 - specificity", ylab="Sensitivity",
                caption='"i vs j": cases are class i, controls class j, ranked by the ' + ("marker." if self.type == "marker" else "probability of class i.")
                        + (" The dashed diagonal is no separation." if d.on("reference") else ""))
        return Table({"pair": c["pair"], "fpr": fpr, "sensitivity": c["sensitivity"]})


def _predictors(x, data, n):
    """The matrix of the predictors and the names of its columns (None: none)."""
    if isinstance(x, str) or isinstance(x, (list, tuple)) and x and all(isinstance(k, str) for k in x):
        if data is None:
            raise InvalidInputError("x names columns, but no data was given")
        if isinstance(x, str):
            x = column(x, data, "x")
        else:
            x = {k: column(k, data, "x") for k in x}
    names = [str(k) for k in column_names(x)] if is_data(x) and np.ndim(x) != 1 else None
    try:
        P = np.asarray(np.column_stack([np.asarray(x[k], dtype=np.float64) for k in column_names(x)]) if names else x, dtype=np.float64)
    except (TypeError, ValueError):
        raise InvalidTypeError("x must be numeric: a matrix of class probabilities or one marker") from None
    marker = P.ndim == 1
    P = np.ascontiguousarray(P.reshape(-1, 1) if marker else P)
    if P.ndim != 2:
        raise InvalidTypeError("x must be numeric: a matrix of class probabilities or one marker")
    if len(P) != n:
        raise InvalidInputError(f"x has {len(P)} rows but outcome has {n} values")
    if not np.isfinite(P).all():
        raise InvalidInputError("x has missing or infinite values")
    return P, names, marker


@public()
def roc_multiclass(x, outcome, data=None, weights=None, level=0.95, B=1000, rng=None):
    """Area under the ROC curve for more than two classes.

    The measure M of Hand and Till (2001): the mean over all pairs of classes of the probability that the classes of the pair are ordered correctly.

    Use it when the outcome has three or more classes and a probability of every class, or one marker for ordered classes, is to be judged.

    Use something else when the outcome is binary or a time to an event (:func:`roc_curve`).

    Parameters
    ----------
    x : array-like, data frame, str or list of str
        The probabilities of the classes, one column per class (named like the classes, or in the order of the levels), or one numeric marker when the classes are ordered.
    outcome : array-like or str
        The classes: a categorical, texts or whole numbers, or the name of a column of `data`.
    data : pandas or polars data frame, or dict of columns, optional
        Holds `outcome` (and `x` given as names of columns).
    weights : array-like or str, optional
        Case weights (an extension of the measure).
    level : float
        Confidence level of the bootstrap interval.
    B : int
        Number of bootstrap samples (at least 100); 0 for no interval.
    rng : int or numpy.random.Generator
        Required for ``B > 0``. A whole number gives the samples of R with ``rng = "core"`` and that seed.

    Returns
    -------
    SurvXMultiROC
        ``auc`` (M, se, lower, upper), ``pairs`` (class1, class2, a12, a21, auc), ``curves`` (the empirical curve of every ordered pair), ``counts`` and ``notes``;
        ``plot()`` draws the curves.

    Notes
    -----
    A(i|j) is the probability that a member of class j has a smaller probability of class i than a member of class i (ties one half); A(i, j) is the mean of A(i|j) and
    A(j|i), and M the mean of A(i, j) over the pairs (Hand and Till 2001, equations 3 and 7). With one marker A(i, j) is the probability that the later class has the larger
    value, so values below 0.5 are possible (an extension). The measure does not depend on the proportions of the classes. The source gives no analytic variance; the
    interval is the percentile bootstrap of the subjects.

    Interpreting the result. 1 means that every pair of classes is separated completely, 0.5 that there is no separation on average. The table of pairs shows which classes
    are hard to tell apart.

    References
    ----------
    Hand DJ, Till RJ (2001) A simple generalisation of the area under the ROC curve for multiple class classification problems. Machine Learning 45:171-186.

    All references: ``sx_references("roc_multiclass")``.

    See Also
    --------
    roc_curve

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(1)
    >>> k = g.integers(0, 3, 150)
    >>> r = survx.roc_multiclass(g.normal(k), np.array(["a", "b", "c"])[k], B=200, rng=1)
    >>> bool(r.auc["lower"][0] < r.auc["auc"][0] < r.auc["upper"][0])
    True
    >>> ax = r.plot()
    """
    outcome = column(outcome, data, "outcome")
    if isinstance(outcome, (bytes, dict)) or callable(outcome) or np.ndim(outcome) != 1:
        raise InvalidTypeError("outcome must be a vector with the class of every subject, or the name of a column of data")
    f = as_factor(as_column("outcome", outcome))
    if f.is_na().any():
        raise InvalidInputError("outcome has missing values")
    f = droplevels(f)
    classes, n = list(f.levels), len(f)
    K, y = len(classes), np.ascontiguousarray(f.codes, dtype=np.int32)
    if K < 3:
        raise InvalidInputError(f"outcome has {K} classes; with two classes use roc_curve(x, outcome = )")
    P, names, marker = _predictors(x, data, n)
    if not marker:
        if P.shape[1] != K:
            raise InvalidInputError(f"x has {P.shape[1]} columns but outcome has {K} classes: give one column per class")
        if names is not None and set(classes) <= set(names):
            P = np.ascontiguousarray(P[:, [names.index(k) for k in classes]])
        elif names is not None and not all(k.lstrip("V").isdigit() for k in names):
            raise InvalidInputError(f"the columns of x are not named like the classes ({', '.join(classes)})")
    w, _ = _design(weights, None, n, "roc_multiclass", data)
    level, B = _level(level), replicates(B)
    r = _mann_whitney(y, P, w, K)
    if r is None:
        raise InvalidInputError("every class needs at least one subject with a positive weight")
    A, M = r
    ij = np.array(list(combinations(range(K), 2))).T
    one, two, name = A[ij[0], ij[1]], A[ij[1], ij[0]], np.array(classes, dtype=object)
    pairs = Table({"class1": name[ij[0]], "class2": name[ij[1]], "a12": one, "a21": two, "auc": _ew.ew(_ew.MUL, _ew.ew(_ew.ADD, one, two), 0.5)})
    # the curves of the ordered pairs: cases class i, controls class j, by the probability of class i (the marker: the later class)
    cases, controls = (ij[::-1] if marker else np.concatenate([ij, ij[::-1]], axis=1))
    room = (1 if marker else 2) * ((K - 1) * n + K * (K - 1) // 2)
    m, sens, spec = np.empty(len(cases), dtype=np.int32), np.empty(room), np.empty(room)
    check(lib.sc_roc_pairs(n, K, y, P.shape[1], P, w, m, sens, spec), "ROC curve")
    both = np.repeat(np.array([f"{classes[i]} vs {classes[j]}" for i, j in zip(cases, controls)], dtype=object), m)
    rows = len(both)
    curves = {"pair": both, "cases": np.repeat(name[cases], m), "controls": np.repeat(name[controls], m), "sensitivity": sens[:rows].copy(), "specificity": spec[:rows].copy()}
    limits, notes, seed = [np.array([np.nan])] * 3, [], None
    if B > 0:
        seed = resolve_seed(rng)
        each = np.full(B, np.nan)
        for b, i in enumerate(_core.resample(n, B, seed)):
            q = _mann_whitney(y[i], P[i], None if w is None else w[i], K)
            if q is not None:
                each[b] = q[1]
        limits, bad = _roc._summary(each.reshape(-1, 1), level), int(np.count_nonzero(np.isnan(each)))
        notes.append(f"percentile interval from {B} bootstrap samples of the subjects" + (f"; {bad} samples without a subject of every class were left out" if bad else ""))
    if marker:
        notes.append("one marker for ordered classes: A(i, j) is the probability that the later class has the larger value (an extension of Hand & Till 2001)")
    if w is not None:
        notes.append("case weights: the weighted Mann-Whitney statistic (an extension)")
    record = Record("roc_multiclass", {"x": x, "outcome": outcome, "weights": weights, "level": level, "B": B, "rng": None}, seed=seed, seed_from=None if seed is None else _origin(rng))
    return SurvXMultiROC(settings=record, _record=record, model_call="roc_multiclass(x, outcome)", classes=classes, counts=np.array([np.count_nonzero(y == k) for k in range(K)]), type="marker" if marker else "probabilities",
                         pairs=pairs, auc=Table({"auc": np.array([M]), **dict(zip(("se", "lower", "upper"), limits))}), curves=Table(curves), level=level, B=B, notes=notes)
