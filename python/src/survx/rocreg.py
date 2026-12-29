"""roc_reg(): ROC curves with covariates (r/R/zzg-rocreg.R; ADR-018). The models are fitted and the curves computed in the core (survcore/rocreg.hpp)."""
from types import SimpleNamespace

import numpy as np

from . import _core, _ew, _render, _roc
from . import _format as fmt
from ._args import Unset, UnsetInt, public
from ._errors import ConvergenceError, InvalidInputError, InvalidTypeError, SurvXError
from ._formula import (FormulaError, _all_vars, _kinds, check_collinear, delete_response, model_frame, model_matrix, refuse_offset, some_rows, sx_new_x, terms_formula, x_levels)
from ._lib import lib
from ._models import chosen_rows
from ._plot._figure import figure
from ._result import Result
from ._reval import Env
from ._rlang import parse_formula
from ._rng import resolve_seed
from ._rvalues import Char, Factor, as_column, as_factor, column_names, interaction, is_data, take
from ._settings import Record
from ._sources import column
from ._validate import numeric_vector, whole
from .metrics import _level
from .results import NamedMatrix, NamedVector, RList, Table
from .roc import _positive_times, _quartiles, cases, panel, square
from .rocx import _origin, replicates

APPROACH = {"induced": "induced (location models of the marker in cases and controls)", "direct": "direct regression of the curve (ROC-GLM)",
            "adjusted": "covariate-adjusted curve (placement values)", "survival": "covariate-specific time-dependent curve (Song & Zhou 2008)"}
WAY, ERRORS, LINK, DEFINITION, POINTS = Unset("induced"), Unset("normal"), Unset("probit"), Unset("cumulative"), UnsetInt(19)


def _new_design(frame, newdata, what):
    """The design matrix (intercept first) of new covariate values."""
    try:
        X, names = sx_new_x(frame, some_rows(newdata))
    except FormulaError as e:
        raise FormulaError(str(e).replace("newdata", what)) from None
    if np.isnan(X).any():
        raise InvalidInputError(f"{what} has missing values")
    return np.ascontiguousarray(np.column_stack([np.ones(len(X)), X]))


def _typical(env, variables, rows):
    """One row of typical covariate values: the medians of numbers, the first level of categories."""
    out = {}
    for k in variables:
        v = take(as_column(k, env.get(k)), rows)
        if isinstance(v, np.ndarray):
            out[k] = _core.quantile(np.ascontiguousarray(v), [0.5], 7)
        elif isinstance(v, Factor) and v.logical:
            out[k] = np.array([False])
        elif isinstance(v, (Factor, Char)):
            out[k] = np.array([as_factor(v).levels[0]], dtype=object)
        else:
            raise InvalidInputError(f"the covariate '{k}' has no typical value: give at, a data frame of covariate values")
    return out


WHY = {-3: "there is no case, no control or no event", -4: "the covariates of a group are collinear or leave no residual variation of the marker"}


def _fit(m, s, Zn, rows=None):
    """The model of a sample: its coefficients, the sensitivities (by covariate value, then time, then false positive rate) and the areas."""
    pick = (lambda v: v) if rows is None else (lambda v: v[rows])
    x, Z = pick(m.x), pick(m.Z)
    (n, p), fpr, nz = Z.shape, s["fpr"], len(Zn)
    ng, way = len(fpr), s["approach"]
    cells = nz * len(s["times"]) if way == "survival" else 1 if way == "adjusted" else nz
    sens, auc, coef, error = np.empty(cells * ng), np.empty(cells), np.empty(0), ("normal", "empirical").index(s["errors"])
    if way == "survival":
        one, two = np.empty(p), np.empty(p)
        rc = lib.sc_rocreg_surv(n, pick(m.time), pick(m.status), x, p - 1, np.ascontiguousarray(Z[:, 1:]), ("cumulative", "incident").index(s["definition"]), len(s["times"]), s["times"],
                                nz, np.ascontiguousarray(Zn[:, 1:]), ng, fpr, one, two, sens, auc)
        coef = np.concatenate([one, two])
    elif way == "induced":
        one, two = np.empty(2 * p), np.empty(2)
        rc = lib.sc_rocreg_induced(n, pick(m.y), x, p, Z, error, nz, Zn, ng, fpr, one, two, sens, auc, np.empty(2 * nz))
        coef = np.concatenate([one, two])
    elif way == "direct":
        coef = np.empty(p + 1)
        rc = lib.sc_rocreg_glm(n, pick(m.y), x, p, Z, error, _roc.LINKS.index(s["link"]), len(s["points"]), s["points"], nz, Zn, ng, fpr, coef, sens, auc, np.zeros(1, dtype=np.int32))
    else:
        rc = lib.sc_roc_adjusted(n, pick(m.y), x, p, Z, pick(m.strata) if s["stratified"] else None, 0 if s["stratified"] else error + 1, ng, fpr, sens, auc, None)
    if rc:
        why = {**WHY, **({-3: "a stratum of a case has no control, or there is no case or control"} if way == "adjusted" else {}),
               -5: "the Cox model of the time cannot be fitted" if way == "survival" else "the ROC-GLM does not converge (perfect separation at some false positive rates)"}
        raise (ConvergenceError if rc == -5 else InvalidInputError)(f"roc_reg(): {why.get(rc, f'internal error code {rc}')}")
    return SimpleNamespace(coef=coef, sens=sens, auc=auc)


def _coefficient_names(names, s):
    k, way = len(names), s["approach"]
    if way == "induced":
        return ["controls"] * k + ["cases"] * k + ["controls", "cases"], names * 2 + ["sigma"] * 2
    if way == "direct":
        return ["ROC curve"] * (k + 1), [*names, f"{s['link']}(fpr)"]
    return ["Cox model"] * k + ["marker model"] * k, ["marker", *names[1:], *names]


class SurvXROCReg(Result):
    """The result of :func:`roc_reg`. Attributes: ``auc`` (one row for every covariate value and time), ``curves``, ``coefficients`` and ``at`` (None for the adjusted curve),
    ``approach``, ``n``, ``counts``, ``level``, ``B``, ``notes``, ``settings`` and ``model_call``. The column ``at`` of the tables is the number of the row of the
    covariate values, from 1."""
    _r_class = "SurvXROCReg"
    _slots = ("model_call", "approach", "settings", "coefficients", "at", "curves", "auc", "n", "counts", "level", "B", "notes", "data")

    def _undefined_text(self, generic):
        if generic == "simulate":
            return "simulate() is not defined for the result of roc_reg(): the models describe the marker and its accuracy, not the event times"
        return f"{generic}() is not defined for the result of roc_reg(); use summary(), coef(), confint(), predict(), to_frame() and plot()"

    def _method_keys(self):
        return [*{"induced": ["pepe2003"], "direct": ["alonzo_pepe2002", "pepe2003"], "adjusted": ["janes_pepe2009"], "survival": ["song_zhou2008", "cox1972", "breslow1974"]}[self.approach],
                *(["efron1993"] if self.B else [])]

    def _places(self):
        """The covariate values as texts, one for every row of the table of the areas."""
        if self.approach == "adjusted":
            return ["adjusted"]
        at = self.at.to_dict()
        if not at:
            return ["all"] * len(self.auc)
        one = lambda v: fmt.format_real([v], 4, trim=True)[0] if isinstance(v, (int, float)) and not isinstance(v, bool) else str(v).upper() if isinstance(v, bool) else str(v)
        each = [", ".join(f"{k} = {one(v)}" for k, v in zip(at, row)) for row in zip(*(v.tolist() for v in at.values()))]
        return [each[int(i) - 1] for i in self.auc["at"]]

    def __repr__(self):
        s, a, c, way, num = self.settings, self.auc, self.coefficients, self.approach, _render.num
        out = [f"ROC curve with covariates: {APPROACH[way]}",
               f"  marker {s['marker']}; {self.n} subjects ({', '.join(f'{v} {k}' for k, v in self.counts.items())})" + (f"; {s['definition']} cases" if way == "survival" else "")
               + (f"; {s['errors']} errors" if way in ("induced", "direct") or way == "adjusted" and not s["stratified"] else "") + (f"; {s['link']} link" if way == "direct" else "")
               + ("; stratified controls" if s["stratified"] else "")]
        if c is not None:
            out += ["", "Coefficients:", *_render.table_lines({"model": c["group"], "term": c["term"], "estimate": num(c["estimate"], 4), "se": num(c["se"], 4)})]
        table = {"at": self._places(), **({"time": fmt.format_real(a["time"])} if way == "survival" else {}), "auc": num(a["auc"]),
                 **({"lower": num(a["lower"]), "upper": num(a["upper"])} if self.B else {})}
        return "\n".join([*out, "", "Area under the curve" + (f" ({_render.pct(self.level)} intervals)" if self.B else "") + ":", *_render.table_lines(table),
                          *(["", *(f"Note: {k}" for k in self.notes)] if self.notes else [])])

    def summary(self):
        """The object itself: the print is the summary."""
        return self

    @public(what=("auc", "curves", "coefficients", "at"))
    def to_frame(self, what="auc"):
        """The areas, the points of the curves, the coefficients or the covariate values, as a pandas data frame."""
        out = getattr(self, what)
        if out is None:
            raise InvalidInputError(f"the covariate-adjusted curve has no {what}")
        return out.to_frame()

    def coef(self):
        """The coefficients, named by model and term."""
        c = self.coefficients
        if c is None:
            raise InvalidInputError("the covariate-adjusted curve has no coefficients")
        return NamedVector(c["estimate"], [f"{g}: {t}" for g, t in zip(c["group"], c["term"])])

    def confint(self, parm=None, level=None):
        """The confidence limits of the areas.

        Parameters
        ----------
        parm : str, int or list, optional
            Names or numbers (from 0) of the rows; None: all.
        level : float, optional
            The level of the analysis; another one needs a new call of :func:`roc_reg`.
        """
        if level is not None and _level(level) != self.level:
            raise InvalidInputError(f"the intervals were computed at level {fmt.format_real([self.level], trim=True)[0]}; call roc_reg(level = {level})")
        a, names = self.auc, self._places()
        if self.approach == "survival":
            names = [f"{k} (time {t})" for k, t in zip(names, _render.trimmed(a["time"]))]
        rows = list(range(len(names))) if parm is None else chosen_rows(parm, names, "row")
        return NamedMatrix(np.column_stack([a["lower"], a["upper"]])[rows], [names[i] for i in rows], ["lower", "upper"])

    @public()
    def predict(self, newdata):
        """The areas and curves at other covariate values.

        Parameters
        ----------
        newdata : data frame or dict of columns
            Covariate values, one row for each curve.

        Returns
        -------
        RList
            ``auc`` and ``curves``: tables with the number of the row of newdata (``at``, from 1).
        """
        if self.approach == "adjusted":
            raise InvalidInputError('the covariate-adjusted curve is one curve for all covariate values; use to_frame(what = "curves")')
        Zn, s = _new_design(self.data.frame, newdata, "newdata"), self.settings
        q, (cell, curve) = _fit(self.data, s, Zn), _layout(len(Zn), s)
        return RList(auc=Table({**cell, "auc": q.auc}), curves=Table({**curve, "sensitivity": q.sens}))

    @figure(omit=("shade",))
    def plot(self, d, time=None, grid=False):
        """The ROC curves at the covariate values.

        Parameters
        ----------
        time : float or list, optional
            Evaluated times (approach "survival"). None: every time for one covariate value, the last one for several.
        interval : bool
            The pointwise bootstrap bands.
        reference : bool
            The line of no separation.
        grid : bool
            Light grid lines.
        title, subtitle, xlab, ylab, caption, xlim, ylim, xticks, yticks, xscale, yscale, legend, col, lty, lwd, marker, alpha, ax, figsize, style
            As for the figure of :func:`km`.

        Returns
        -------
        FigureResult
            With ``fig``, ``ax``, ``lines``, ``bands``, ``legend``, ``texts``, ``plot_data()`` and ``save(file)``.
        """
        a, c, survival, times = self.auc, self.curves, self.approach == "survival", self.settings["times"]
        cells, places = np.arange(len(a)), self._places()
        if survival:
            chosen = (times[-1:] if len(self.at) > 1 else times) if time is None else numeric_vector(np.atleast_1d(time) if np.isscalar(time) else time, "time")
            if not len(chosen) or not np.isin(chosen, times).all():
                raise InvalidInputError(f"time must be one of: {', '.join(_render.trimmed(times))}")
            cells = np.flatnonzero(np.isin(a["time"], chosen))
            if len(chosen) > 1:
                several = len(set(places)) > 1
                places = [(f"{p}, " if several else "") + f"time {t}" for p, t in zip(places, _render.trimmed(a["time"]))]
        elif time is not None:
            raise InvalidInputError("a binary outcome has no time")
        d.series([f"{places[i]} (AUC {_render.num(a['auc'][i])[0]})" for i in cells])
        ax, size = panel(d, grid), len(self.settings["fpr"])
        d.reference_line(ax)
        rows = np.concatenate([np.arange(i * size, (i + 1) * size) for i in cells])
        for i, r in enumerate(rows.reshape(-1, size)):
            if self.B:
                d.band(ax, i, c["fpr"][r], c["lower"][r], c["upper"][r])
            d.line(ax, i, c["fpr"][r], c["sensitivity"][r], zorder=2.2)
        square(ax)
        title = "Covariate-adjusted ROC curve" if self.approach == "adjusted" else "Covariate-specific ROC curves" if not survival else \
            "Time-dependent ROC curves" + (f" at time {_render.trimmed(chosen)[0]}" if len(chosen) == 1 else "")
        way = APPROACH[self.approach]
        d.texts(title=title, subtitle=f"{way[0].upper()}{way[1:]}; marker {self.settings['marker']}", xlab="1 - specificity", ylab="Sensitivity",
                caption=" ".join([*(["The dashed diagonal is no separation."] if d.on("reference") else []),
                                  *([f"Shaded: pointwise {_render.pct(self.level)} bootstrap intervals."] if self.B and d.on("interval") else [])]))
        return Table({"curve": np.repeat(_roc.objects(d.names), size), **{k: c[k][rows] for k in c.names}})


def _layout(nz, s):
    """The first columns of the table of the areas and of that of the curves."""
    times, fpr = s["times"] if s["approach"] == "survival" else np.array([np.nan]), s["fpr"]
    at, time = np.repeat(np.arange(1, nz + 1), len(times)), np.tile(times, nz)
    return {"at": at, "time": time}, {"at": np.repeat(at, len(fpr)), "time": np.repeat(time, len(fpr)), "fpr": np.tile(fpr, len(at))}


def _samples(m, s, units, B, seed):
    """The rows of the bootstrap samples: whole clusters, subjects, or cases and controls separately."""
    if units is not None:
        return ([np.concatenate([units[g] for g in d]) for d in _core.resample(len(units), B, seed)], "whole clusters")
    if s["approach"] == "survival":
        return _core.resample(len(m.x), B, seed), "subjects"
    groups = [np.flatnonzero(m.y == k) for k in (0, 1)]
    draws = [_core.resample(len(g), B, _core.stream(seed, k)) for k, g in enumerate(groups)]
    return (np.concatenate([g[d[b]] for g, d in zip(groups, draws)]) for b in range(B)), "cases and controls separately"


@public(approach=tuple(APPROACH), errors=("normal", "empirical"), link=_roc.LINKS, definition=("cumulative", "incident"))
def roc_reg(formula, data, outcome=None, time=None, status=None, approach=WAY, errors=ERRORS, link=LINK, stratified=False, at=None, times=None, definition=DEFINITION, points=POINTS,
            cluster=None, level=0.95, B=1000, rng=None):
    """ROC curves with covariates.

    ROC curves and areas of a continuous marker at given covariate values, or averaged over them: induced from location models of the marker, by direct regression of the
    curve (ROC-GLM), the covariate-adjusted curve, and time-dependent curves of censored outcomes.

    Use it when the accuracy of a marker depends on covariates, or the marker itself does (age, centre, sex), so that a pooled curve is misleading.

    Use something else when there are no covariates (:func:`roc_curve`), or the question is the accuracy of a model that contains the covariates.

    Parameters
    ----------
    formula : str
        Marker on the left, covariates on the right: ``"marker ~ age + sex"``.
    data : pandas or polars data frame, or dict of columns
    outcome : array-like or str, optional
        Binary outcome: 0/1, logical or a categorical with two levels (the second level is the case).
    time, status : array-like or str, optional
        Censored outcome (0 censored, 1 event), for "survival".
    approach : {"induced", "direct", "adjusted", "survival"}
        Default: "survival" with `time` and `status`, otherwise "induced".
    errors : {"normal", "empirical"}
        Distribution of the residuals of the location model of the marker.
    link : {"probit", "logit"}
        Link of the ROC-GLM ("direct").
    stratified : bool
        "adjusted": compare each case with the controls of the same combination of the covariates instead of a location model.
    at : data frame or dict of columns, optional
        Covariate values at which curves are given; default the medians of numbers and the first levels of categories. Not used by "adjusted".
    times : float or array-like, optional
        Times of the time-dependent curves; default the quartiles of the event times.
    definition : {"cumulative", "incident"}
        Events by time t or at time t ("survival").
    points : int
        Number of equally spaced false positive rates of the ROC-GLM (at least 2).
    cluster : array-like or str, optional
        Cluster identifier; whole clusters are resampled.
    level : float
        Confidence level.
    B : int
        Number of bootstrap samples (at least 100); 0 for no intervals.
    rng : int or numpy.random.Generator
        Required for ``B > 0``. A whole number gives the samples of R with ``rng = "core"`` and that seed.

    Returns
    -------
    SurvXROCReg
        ``coefficients``, ``at``, ``curves`` (at, time, fpr, sensitivity, lower, upper), ``auc`` (at, time, auc, se, lower, upper) and ``notes``; ``at`` in the tables is
        the row of the covariate values, from 1. ``coef()``, ``predict(newdata)``, ``confint()``, ``to_frame()`` and ``plot()`` are available.

    Notes
    -----
    The curve at the covariate value z is ``ROC_z(t) = S_D(S_C^{-1}(t | z) | z)`` with S_D and S_C the survivor functions of the marker in cases and controls. "induced"
    fits a linear model of the marker in the controls and in the cases (Pepe 2003, Result 6.4). "direct" models the curve, ``g(z'b + c g^{-1}(t))``, by binary regression of
    the indicators that the placement value of a case is at most t (Alonzo and Pepe 2002). "adjusted" is the covariate-adjusted curve of Janes and Pepe (2009), one curve
    for all covariate values. "survival" uses a Cox model of the time on marker and covariates and a location model of the marker with the empirical distribution of its
    residuals (Song and Zhou 2008).

    Intervals are percentile bootstrap intervals; cases and controls are resampled separately, or subjects or clusters. Case weights are not accepted. For "survival" they
    covered 0.92 to 0.93 instead of 0.95 in simulations with 300 and 1000 subjects (600 samples each): slightly too narrow.

    Interpreting the result. The curve at z compares cases and controls who have these covariate values. The adjusted curve is a weighted average of these curves over the
    covariates of the cases; it is not the pooled curve, which also contains the differences of the covariates between cases and controls.

    Assumptions. A linear effect of the covariates on the location of the marker and constant residual variation in each group ("induced"); the form of the curve
    ("direct"); proportional hazards and independent censoring ("survival").

    References
    ----------
    Pepe MS (2003) The Statistical Evaluation of Medical Tests for Classification and Prediction. Oxford University Press.

    Alonzo TA, Pepe MS (2002) Distribution-free ROC analysis using binary regression techniques. Biostatistics 3:421-432.

    Janes H, Pepe MS (2009) Adjusting for covariate effects on classification accuracy using the covariate-adjusted ROC curve. Biometrika 96:371-382.

    Song X, Zhou XH (2008) A semiparametric approach for the covariate specific ROC curve with survival outcome. Statistica Sinica 18:947-965.

    All references: ``sx_references("roc_reg")``.

    See Also
    --------
    roc_curve, assess

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(1)
    >>> age, disease = g.normal(size=200), g.integers(0, 2, 200)
    >>> data = {"age": age, "disease": disease, "marker": 0.5 * age + disease * (1 + 0.3 * age) + g.normal(size=200)}
    >>> r = survx.roc_reg("marker ~ age", data, outcome="disease", at={"age": [-1, 1]}, B=200, rng=1)
    >>> bool(r.auc["auc"][0] < r.auc["auc"][1])
    True
    >>> ax = r.plot()
    >>> len(r.predict({"age": [0]})["auc"]["auc"])
    1
    """
    censored = time is not None or status is not None
    way = "survival" if approach is WAY and censored else str(approach)
    if way == "survival":
        if time is None or status is None:
            raise InvalidInputError('approach = "survival" needs time and status')
        if outcome is not None:
            raise InvalidInputError("give outcome (binary) or time and status (censored), not both")
    else:
        if outcome is None:
            raise InvalidInputError(f'approach = "{way}" needs outcome, the binary outcome')
        if censored or times is not None:
            raise InvalidInputError(f'{"time and status are" if censored else "times is"} used with approach = "survival"')
    for name, given, use in (("errors", errors is not ERRORS, ("induced", "direct", "adjusted")), ("link", link is not LINK, ("direct",)), ("stratified", stratified, ("adjusted",)),
                             ("points", points is not POINTS, ("direct",)), ("definition", definition is not DEFINITION, ("survival",))):
        if given and way not in use:
            raise InvalidInputError(f'{name} is not used with approach = "{way}"')
    if stratified and errors is not ERRORS:
        raise InvalidInputError("errors is not used with stratified = TRUE")
    if way == "adjusted" and at is not None:
        raise InvalidInputError("the covariate-adjusted curve is one curve for all covariate values: at is not used")
    level, B, points = _level(level), replicates(B), whole(points, "points", 2)

    # the marker and its covariates on the rows without a missing value
    tt = terms_formula(parse_formula(formula), data_names=Env(data).names)
    if tt.lhs is None:
        raise FormulaError("formula must be marker ~ covariates")
    refuse_offset(tt)
    if not tt.intercept:
        raise FormulaError("the formula of the covariates keeps the intercept")
    mf = model_frame(tt, data)
    n0, tt = mf.nrow_data, mf.terms

    def of_rows(v, name):
        v = column(v, data, name)
        if np.ndim(v) != 1 or len(v) != n0:
            raise InvalidInputError(f"{name} must have one value per row of data")
        return v
    m, keep = SimpleNamespace(), np.ones(mf.nrow, dtype=bool)
    if way == "survival":
        tm, st = (numeric_vector(of_rows(v, k), k, allow_bool=k == "status")[mf.rows] for v, k in ((time, "time"), (status, "status")))
        keep &= ~np.isnan(tm) & ~np.isnan(st)
    else:
        y = cases(of_rows(outcome, "outcome"), data, missing=True)[mf.rows]
        keep &= y >= 0
    if cluster is not None:
        codes = as_factor(as_column("cluster", of_rows(cluster, "cluster"))).codes[mf.rows]
        keep &= codes >= 0
    if not keep.any():
        raise InvalidInputError("every row of data has a missing value in a variable of the model")
    mf = mf.subset(keep)
    x, marker, n, omitted = mf.columns[0], mf.names[0], mf.nrow, n0 - mf.nrow
    if not isinstance(x, np.ndarray) or not np.isfinite(x).all():
        raise InvalidInputError("the marker (left side of formula) must be a numeric variable with finite values")
    rhs = delete_response(tt)
    Z, names, _, contrasts = model_matrix(rhs, mf)
    if not np.isfinite(Z).all():
        raise InvalidInputError("the covariates have infinite values")
    check_collinear(Z[:, 1:], names[1:])
    m.x, m.Z = np.ascontiguousarray(x), Z
    m.frame = SimpleNamespace(terms=tt, xlevels=x_levels(tt, mf), contrasts=contrasts, kinds=_kinds(mf), X=Z[:, 1:], colnames=names[1:])
    if way == "survival":
        m.time, st = np.ascontiguousarray(tm[keep]), st[keep]
        if not np.isfinite(m.time).all() or (m.time < 0).any():
            raise InvalidInputError("time must be non-negative numbers")
        if not np.isin(st, (0, 1)).all():
            raise InvalidInputError("status must be 0 (censored) or 1 (event): competing events are not covered by Song & Zhou (2008)")
        m.status = np.ascontiguousarray(st, dtype=np.int32)
        events = int(np.count_nonzero(m.status))
        if not events:
            raise InvalidInputError("there is no event")
        times, counts = _positive_times(times, lambda: _quartiles(m.time[m.status == 1])), {"events": events, "censored": n - events}
    else:
        m.y = np.ascontiguousarray(y[keep])
        events = int(np.count_nonzero(m.y))
        if events in (0, n):
            raise InvalidInputError("the outcome needs at least one case and one control")
        counts = {"cases": events, "controls": n - events}
    s = {"approach": way, "errors": str(errors), "link": str(link), "stratified": bool(stratified), "times": times, "definition": str(definition),
         "points": np.asarray(_ew.ew(_ew.DIV, np.arange(1.0, points + 1), points + 1)), "fpr": np.asarray(_ew.ew(_ew.DIV, np.arange(101.0), 100)), "marker": marker}
    env, rows = Env(data, train=False), mf.rows
    used = [k for k in dict.fromkeys(k for v in rhs.variables for k in _all_vars(v)) if k in env.names]
    if stratified:
        if not used:
            raise InvalidInputError("stratified = TRUE needs covariates")
        m.strata = np.ascontiguousarray(interaction([take(as_column(k, env.get(k)), rows) for k in used], drop=True).codes, dtype=np.int32)
    if way == "adjusted":
        Zn = Z[:1]
    else:
        if at is None:
            at = _typical(env, used, rows)
        elif not is_data(at) or not column_names(at) or not len(at[column_names(at)[0]]):
            raise InvalidInputError("at must be a data frame (pandas or polars) or a dict of columns with covariate values")
        Zn = _new_design(m.frame, at, "at") if column_names(at) else np.ones((1, 1))
        at = {str(k): np.asarray(at[k]) for k in column_names(at)}
    est = _fit(m, s, Zn)

    # the percentile bootstrap (Efron and Tibshirani 1993)
    notes, seed, boot = [], None, {}
    if B > 0:
        seed = resolve_seed(rng)
        units = None if cluster is None else [np.flatnonzero(codes[keep] == g) for g in np.unique(codes[keep])]
        samples, how = _samples(m, s, units, B, seed)
        each = {k: np.full((B, len(getattr(est, k))), np.nan) for k in ("auc", "sens", "coef")}
        for b, i in enumerate(samples):
            try:
                q = _fit(m, s, Zn, i)
            except SurvXError:                                 # no estimate in this sample
                continue
            for k, v in each.items():
                v[b] = getattr(q, k)
        failed = int(np.count_nonzero(~np.isfinite(each["auc"]).any(axis=1)))
        if B - failed < 2:
            raise ConvergenceError("no bootstrap sample gave an estimate")
        boot = {k: _roc._summary(v, level) for k, v in each.items()}
        notes.append(f"percentile intervals from {B} bootstrap samples; {how} resampled")
        if failed:
            notes.append(f"{failed} samples gave no estimate and were left out")
    elif rng is not None:
        raise InvalidInputError("rng is used only with B > 0")
    limits = lambda k: dict(zip(("se", "lower", "upper"), boot.get(k) or [np.full(len(getattr(est, k)), np.nan)] * 3))
    cell, curve = _layout(len(Zn), s)
    if not B and cluster is not None:
        notes.append("clusters have no effect without a standard error (B = 0)")
    if omitted:
        notes.append(f"{omitted} rows with missing values were left out")
    if way == "direct":
        notes.append(f"false positive rates of the estimating equation: {points} equally spaced values")
    group, term = _coefficient_names(names, s) if way != "adjusted" else ((), ())
    curves = limits("sens")
    record = Record("roc_reg", {"formula": formula, "outcome": outcome, "time": time, "status": status, **{k: v for k, v in s.items() if k not in ("points", "fpr", "marker")}, "points": points,
                                "cluster": cluster, "level": level, "B": B, "rng": None}, removed=omitted, seed=seed, seed_from=None if seed is None else _origin(rng))
    return SurvXROCReg(model_call=f"roc_reg({formula!r}, approach={way!r})", approach=way, settings=s, _record=record,
                       coefficients=Table({"group": _roc.objects(group), "term": _roc.objects(term), "estimate": est.coef, **limits("coef")}) if group else None,
                       at=None if way == "adjusted" else Table(at), curves=Table({**curve, "sensitivity": est.sens, "lower": curves["lower"], "upper": curves["upper"]}),
                       auc=Table({**cell, "auc": est.auc, **limits("auc")}), n=n, counts=counts, level=level, B=B, notes=notes, data=m)
