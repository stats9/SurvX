"""cif_data(): the curves of the cumulative incidence of fitted models as a table (r/R/cif.R)."""
from collections.abc import Mapping

import numpy as np

from . import _core, _ew
from ._args import public
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._formula import some_rows
from ._lib import lib
from ._models import described_profile, no_supermodel
from ._plot._curves import chosen_causes, grid_step
from ._rng import resolve_seed
from ._settings import Record
from .csc import CauseRows, CSCFit, CurvesByCause, ParCSCFit, bootstrap_curves
from .directcif import DirectCIFFit
from .finegray import FineGrayFit, _cif
from .frailty import FrailtyFit
from .methods import upper_quantile
from .nonparametric import AJFit
from .parametric import LABELS
from .results import Table

TYPES = ("profile", "marginal", "unadjusted")
INTERVALS = ("cloglog", "percentile")
COLUMNS = ("model", "cause", "profile", "time", "cif", "se", "lower", "upper", "step", "method")
WHO = "cif_data() and cif_plot()"
WHAT = "models fitted by directcif(), fg(), csc() or an aj() estimate"


# ---------------------------------------------------------------------------------------------- Fine-Gray models
class FineGrayCurves(CurvesByCause):
    """The curves of a fg() model for every cause: the model of another cause has the same covariates and the same modifiers of the fit."""
    _steps, cause_offset = True, None

    def __init__(self, fit):
        self._fit, self.K = fit, _n_causes(fit)

    def __getattr__(self, name):
        return getattr(self._fit, name)

    def _curves_of(self, k, rows, labels, unadjusted, times, conf_int, level, B, seed, interval, name=None):
        """Curves of one cause with bootstrap limits (Efron and Tibshirani 1993), or None when the model cannot be fitted for it."""
        data, B, average, nt = self._fit._rows(), int(B) if conf_int else 0, rows is None, len(times)
        data.cause = int(k)
        if unadjusted:
            data.offset = None
        if data.scan and self.cluster is None:
            new = data.X if average else rows.X
            m = 1 if average else len(new)
            F, se, lower, upper, ok = *(np.empty(m * nt) for _ in range(4)), np.zeros(1, dtype=np.int32)
            rc = lib.sc_cif_bootstrap(0, data.n, data.p, data.time, data.status, data.X, None, None, self.K, data.cause, 1, 1, int(not unadjusted), len(new), new, None,
                                      None, int(average), nt, times, B, seed, level, F, se, lower, upper, ok)
            if rc == -4:
                warn(f"{name}: the model could not be fitted for cause {k}")
                return None
            check(rc, "cif_data")
            fitted, F = int(ok[0]), F.reshape(m, nt)
        else:
            if not average:
                rows, labels = self._with_strata(rows, labels)
            needed = None if data.strata is None else set(data.strata[data.status == k].tolist())       # the strata with events of this cause

            def curves(sample, codes, first=False):
                beta = np.zeros(data.p) if unadjusted else sample.fit(50, 1e-9, codes)["beta"]
                X, strata, offset = (sample.X, sample.strata, sample.offset) if average else (rows.X, rows.strata, None if unadjusted else rows.offset)
                base, X = sample.baseline_for(beta, X)
                if not first and needed is not None and (needed & set(strata.tolist())) - set(base[2].tolist()):
                    raise InvalidInputError("no events in a stratum")
                P = _cif(X, beta, base, times, strata, offset)
                return _core.col_means(P).reshape(1, -1) if average else P
            try:
                F = curves(data, self.cluster, True)
            except SurvXError as e:
                warn(f"{name}: the model could not be fitted for cause {k}: {e}")
                return None
            m = len(F)
            fitted, se, lower, upper = bootstrap_curves(lambda i: curves(data.at(i), None if self.cluster is None else self.cluster[i]), data.n, self.cluster, B, seed,
                                                        level, m * nt)
        if B > 0 and fitted < B:
            warn(f"{name}, cause {k}: {B - fitted} of {B} bootstrap samples could not be fitted")
        if B < 2:
            se, lower, upper = (np.full(m * nt, np.nan) for _ in range(3))
        elif interval == "cloglog":
            lower, upper = _core.cif_interval(F.reshape(-1), se, upper_quantile(level))
        return labels, F, se, lower, upper, f"bootstrap ({fitted} samples)" if B > 1 else "none"


# ---------------------------------------------------------------------------------------------- Aalen-Johansen estimates
def _aj_curves(fit, causes, times, tmax, conf_int, level):
    """The estimate of every group: at the times given, or at its event times up to the last observed time of the group."""
    zq, parts, grid = upper_quantile(level), [], grid_step(fit.time, fit.status, tmax) if times is None else times
    for g, (name, cv) in enumerate(fit.curves.items()):
        at = grid
        if times is None:
            last = _core.reduce(_core.MAX, fit.time[fit.group.codes == g])
            at = np.unique(np.r_[grid[grid <= last], last])
        n = len(at)
        for k in causes:
            F = _core.step_at(cv["time"], cv[f"cif.{k}"], at, 0)
            se = _core.step_at(cv["time"], cv[f"se.{k}"], at, 0) if conf_int else np.full(n, np.nan)
            lower, upper = _core.cif_interval(F, se, zq)
            own = {"cause": np.full(n, k), "profile": np.full(n, name, dtype=object), "time": at, "cif": F, "se": se, "lower": lower, "upper": upper,
                   "step": np.full(n, True), "method": np.full(n, "delta method", dtype=object)}
            if "band" in fit.curves.attrs:                          # simultaneous band of aj(band = ...), missing outside its range
                for v in ("lower", "upper"):
                    given = f"band.{v}.{k}" in cv
                    own[f"band_{v}"] = _core.step_at(cv["time"], cv[f"band.{v}.{k}"], at, np.nan) if given else np.full(n, np.nan)
            parts.append(own)
    return Table({c: np.concatenate([p[c] for p in parts]) for c in parts[0]})


# ---------------------------------------------------------------------------------------------- the models
def _name(m):
    if isinstance(m, AJFit):
        return "Aalen-Johansen"
    if isinstance(m, FineGrayFit):
        return "Fine-Gray"
    if isinstance(m, CSCFit):
        return "cause-specific Cox"
    return "/".join(dict.fromkeys(LABELS[k] for k in m.dist)) + " cause-specific" if isinstance(m, ParCSCFit) else m._name


def _models(x):
    """The models by name: the names given; without names "model 1", "model 2", ...; one model has the name of its kind."""
    if isinstance(x, Mapping) and not isinstance(x, Table):
        names, models = [str(k) for k in x], list(x.values())
    elif isinstance(x, (list, tuple)):
        names, models = [f"model {i + 1}" for i in range(len(x))] if len(x) > 1 else [""], list(x)
    else:
        names, models = [""], [x]
    if not models:
        raise InvalidInputError(f"{WHO}: x must be a fitted model, or a dict or list of fitted models")
    for m in models:
        no_supermodel(m, "cif_data()")
        if isinstance(m, FrailtyFit):
            raise InvalidTypeError('cif_data() does not take a model with frailty(): the curve of a subject depends on the frailty of its cluster. predict(newdata, times, '
                                   'frailty="marginal") gives the cumulative incidence for a new cluster (fg() with frailty()) and frailty="conditional" for the average cluster.')
        if not isinstance(m, (AJFit, FineGrayFit, CSCFit, ParCSCFit, DirectCIFFit)):
            raise InvalidTypeError(f"cif_data() takes {WHAT}; an object of class '{type(m).__name__}' is not one of them (for one event type, predict() gives the survival curves)")
    names = [k or _name(m) for k, m in zip(names, models)]
    if len(set(names)) < len(names):
        raise InvalidInputError(f"{WHO}: the names of the models must differ from each other")
    return dict(zip(names, models))


def _n_causes(m):
    return m.K if isinstance(m, (AJFit, CSCFit, ParCSCFit, DirectCIFFit)) else int(m.status.max())


def _level(models, level):
    """The level given, or that of the aj() estimates among the models when they have one level in common, or 0.95."""
    own = {m.level for m in models if isinstance(m, AJFit)}
    return float(level) if level is not None else own.pop() if len(own) == 1 else 0.95


def _sum_guard(name, t):
    """Fine-Gray models of different causes are fitted separately, so their incidences need not add up to at most one (Austin, Putter, Lee and Steyerberg
    2022; Bonneville, de Wreede and Putter 2024)."""
    causes, bad = np.unique(t["cause"]), []
    if len(causes) < 2:
        return
    for profile in dict.fromkeys(t["profile"]):
        rows = t["profile"] == profile
        at, total = np.unique(t["time"][rows]), None
        if not np.isfinite(t["cif"][rows]).all():                     # an unknown incidence: a covariate value too far from the data
            continue
        for k in causes:
            own = rows & (t["cause"] == k)
            order = np.argsort(t["time"][own], kind="stable")
            F = _core.step_at(t["time"][own][order], t["cif"][own][order], at, 0)
            total = F if total is None else _ew.ew(_ew.ADD, total, F)
        if (total > 1 + 1e-9).any():
            bad.append(profile)
    if bad:
        warn(f"{name}: the cumulative incidences of the causes add up to more than 1 ({'; '.join(bad)}). Fine-Gray models of different causes are fitted separately and need "
             "not be compatible; do not read them as one competing-risks model (Austin et al. 2022; Bonneville et al. 2024). Use csc() for the joint cumulative incidences.")


def _typical_text(models):
    texts = {k: described_profile(m)[1] + ("" if m.offset is None and getattr(m, "cause_offset", None) is None else "; offset at its sample mean")
             for k, m in models.items() if not isinstance(m, AJFit)}
    if len(set(texts.values())) <= 1:
        return f"Typical covariate values: {next(iter(texts.values()))} (mean of numeric, most frequent level of categorical covariates)"
    return "Typical covariate values (mean of numeric, most frequent level of categorical covariates): " + "; ".join(f"{k}: {v}" for k, v in texts.items())


@public(type=TYPES, interval=INTERVALS)
def cif_data(x, newdata=None, cause=None, type="profile", times=None, conf_int=True, level=None, B=200, rng=None, interval="cloglog"):
    """Cumulative incidence curves of one or several fitted models, for every cause, as a table.

    The curves are computed at chosen covariate values, at typical covariate values, as the average over the sample, or from the same models fitted
    without covariates, with pointwise confidence intervals. Use it to tabulate the incidence of every cause over time, to compare several models or a model
    with the non-parametric estimate, or to draw the curves with other graphics; ``fit.plot()`` draws them. For predictions at a few times ``fit.predict()``
    is faster.

    Parameters
    ----------
    x : fit, dict or list of fits
        A model fitted by :func:`directcif`, :func:`fg` or :func:`csc` (Cox or parametric baselines), an :func:`aj` estimate, or a dict from names to
        these for a comparison (models with the same event types; those of a list are named "model 1", "model 2", ...).
    newdata : data frame or dict of columns, or None
        Covariate values, one curve per row, with the variables of strata() and offset(); every value must be known. It takes the place of type. Refused
        when x has only :func:`aj` estimates, which have no covariates.
    cause : int, list of int or None
        The causes; None: all. Curves of all causes are available: a Fine-Gray model and a weighted direct model are fitted again for every other
        cause, with the same covariates, weights, strata, clusters, offsets and entry times.
    type : {"profile", "marginal", "unadjusted"}
        "profile": typical covariate values, the mean of numeric and the most frequent level of categorical covariates, offsets at their mean, with
        strata one curve per stratum. "marginal": the average of the predicted curves of all subjects. "unadjusted": the same model without covariates
        and offsets (cause-specific Cox: the Aalen-Johansen estimate). Without effect on an :func:`aj` estimate, whose curves are those of its groups.
    times : array-like or None
        Times of the curves. None: the event times (step functions) or 201 equally spaced times (parametric curves); the curve of a group of an :func:`aj`
        estimate then ends at the last observed time of the group.
    conf_int : bool
        Pointwise confidence intervals and standard errors; False: these columns are missing.
    level : float or None
        Confidence level. None: that of the :func:`aj` estimates in x when they have one in common, otherwise 0.95.
    B : int
        Bootstrap samples for Fine-Gray and cause-specific Cox models, of subjects or, with cluster(), of whole clusters; fewer than 2: no intervals.
        The other models use the delta method, and B has no effect on them.
    rng : int or numpy.random.Generator
        The random numbers of the bootstrap; required when there is one. A number up to 2**31 - 1 gives the draws of R with ``rng = "core"`` and that seed.
    interval : {"cloglog", "percentile"}
        Limits from the bootstrap standard error on the complementary log-log scale, or the percentiles of the bootstrap curves. No effect on models with
        the delta method.

    Returns
    -------
    Table
        The columns model, cause, profile, time, cif, se, lower, upper, step (True: a step function) and method, and band_lower and band_upper when an
        :func:`aj` estimate has a simultaneous band. ``attrs``: ``description`` (the covariate values), ``level``, ``seed`` (with a bootstrap), ``risk_time``,
        ``risk_entry`` and ``groups`` (times, entry times and groups of the first model, for the numbers at risk).

    Notes
    -----
    A warning tells when the incidences of the causes of a Fine-Gray model add up to more than 1: the models of the causes are fitted separately and need
    not be compatible. A cause whose model cannot be fitted is left out with a warning.

    References
    ----------
    Efron and Tibshirani (1993) An Introduction to the Bootstrap; Kalbfleisch and Prentice (2002) section 8.2; Jeong and Fine (2006) JRSS-C 55:187-200.
    ``sx_references("cif_data")`` gives all of them.

    Examples
    --------
    >>> import numpy as np, survx
    >>> g = np.random.default_rng(6)
    >>> d = {"time": g.exponential(2, 200), "status": g.integers(0, 3, 200), "x": g.normal(size=200)}
    >>> fit = survx.directcif("Event(time, status) ~ x", d)
    >>> t = survx.cif_data(fit, newdata={"x": [0.0, 1.0]}, times=[1, 2])
    >>> both = survx.cif_data({"direct": fit, "Fine-Gray": survx.fg("Event(time, status) ~ x", d)}, times=[1, 2], B=50, rng=1)
    """
    models = _models(x)
    fits, first = list(models.values()), next(iter(models.values()))
    count = {k: _n_causes(m) for k, m in models.items()}
    K = count[next(iter(count))]
    if len(set(count.values())) > 1:
        text = ", ".join(f"'{k}': {v} cause{'' if v == 1 else 's'}" for k, v in count.items())
        raise InvalidInputError(f"{WHO}: the models have different event types ({text}); give the models of one set of event types")
    causes = chosen_causes(cause if cause is None else list(dict.fromkeys(np.atleast_1d(cause).tolist())), K)
    only_aj = all(isinstance(m, AJFit) for m in fits)
    if newdata is not None:
        if only_aj:
            raise InvalidInputError("newdata: an aj() estimate has no covariates; its curves are those of the groups of its formula")
        some_rows(newdata)
    level, B = _level(fits, level), int(B)
    if not 0 < level < 1:
        raise InvalidInputError("level must be one number between 0 and 1")
    drawn = conf_int and B > 1 and any(isinstance(m, (FineGrayFit, CSCFit)) for m in fits)
    seed = resolve_seed(rng) if drawn else 0
    at = None if times is None else np.atleast_1d(np.asarray(times, dtype=np.float64)).copy()
    tmax, parts = _core.reduce(_core.MAX, first.time), []
    for name, m in models.items():
        if isinstance(m, AJFit):
            t = _aj_curves(m, causes, at, tmax, conf_int, level)
        else:
            grid = at if at is not None else _core.seq(0, tmax, 201) if isinstance(m, (DirectCIFFit, ParCSCFit)) else grid_step(m.time, m.status, tmax)
            try:
                t = (FineGrayCurves(m) if isinstance(m, FineGrayFit) else m)._curves(causes, type, newdata, grid, conf_int, level, B, seed, interval, name)
            except SurvXError as e:
                if newdata is None and type == "unadjusted":
                    raise InvalidInputError(f"{name}: the model could not be fitted without covariates: {e}") from None
                raise
            if t is None:                                           # no cause could be fitted; the user was told
                continue
            if isinstance(m, FineGrayFit):
                _sum_guard(name, t)
        parts.append((name, t))
    if not parts:
        raise InvalidInputError("no curve could be computed")
    bands = [c for c in ("band_lower", "band_upper") if any(c in t for _, t in parts)]
    of = lambda t, c: t[c] if c in t else np.full(len(t), np.nan)
    columns = {"model": np.array([name for name, t in parts for _ in range(len(t))], dtype=object)}
    columns.update({c: np.concatenate([of(t, c) for _, t in parts]) for c in (*COLUMNS[1:], *bands)})
    text = "Covariate values given in newdata" if newdata is not None else None if only_aj else {
        "marginal": "Average of the predicted curves of all subjects", "unadjusted": "Models fitted without covariates"}.get(type) or _typical_text(models)
    attrs = {"description": text, "level": level, **({"seed": seed} if drawn else {}), "risk_time": first.time, "risk_entry": getattr(first, "entry", None),
             "groups": np.array([first.group.levels[g] for g in first.group.codes], dtype=object) if isinstance(first, AJFit) else None}
    source = None if not drawn else "generator" if isinstance(rng, np.random.Generator) else "user"
    record = Record("cif_data", {"cause": causes, "type": type, "times": times, "conf_int": conf_int, "level": level, "B": B, "rng": None, "interval": interval},
                    seed=seed if drawn else None, seed_from=source)
    return Table(columns, attrs=attrs, record=record)
