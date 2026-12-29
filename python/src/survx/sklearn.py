"""Estimators and scorers for scikit-learn: the regression models of the package with ``fit(X, y)``, ``predict(X)`` and ``score(X, y)`` (ADR-041).

An optional layer over :func:`cox`, :func:`parsurv`, :func:`fg`, :func:`fg_path`, :func:`csc`, :func:`directcif` and :func:`rforest` that computes nothing itself. It is not imported with
the package and needs scikit-learn 1.6 or later: ``from survx.sklearn import CoxSurvival, make_outcome``.
"""
import inspect
import math

import numpy as np

try:
    from sklearn.base import BaseEstimator
    from sklearn.pipeline import Pipeline
    from sklearn.utils.validation import _check_feature_names, _check_n_features, check_array, check_is_fitted
except ImportError as e:
    raise ImportError("survx.sklearn needs scikit-learn 1.6 or later: pip install -U scikit-learn") from e

from . import _core, _evaluate, _ew
from ._args import Unset, UnsetInt
from ._errors import InvalidInputError, InvalidTypeError
from ._risk import predicted_risk
from ._rvalues import row_na
from ._reval import Env
from ._sources import n_rows
from ._validate import numeric_vector, status_cause
from .cox import cox
from .csc import csc
from .directcif import directcif
from .fg_path import fg_path
from .finegray import fg
from .metrics import auc_t, brier_score
from .parametric import parsurv
from .performance import cindex
from .forest_tools import importance
from .rforest import rforest

__all__ = ["make_outcome", "CoxSurvival", "ParametricSurvival", "FineGraySurvival", "PenalizedFineGray", "CauseSpecificSurvival", "DirectCIFSurvival", "ForestSurvival",
           "cumulative_incidence", "concordance_scorer", "brier_scorer", "integrated_brier_scorer", "auc_scorer"]
TIME, STATUS, ENTRY = ".time", ".status", ".entry"               # the columns of the outcome beside those of X


# ---------------------------------------------------------------------------------------------- the outcome
def make_outcome(time, status, entry=None):
    """The outcome as one array for ``fit(X, y)``, cross-validation and grid search.

    Parameters
    ----------
    time : array-like
        Follow-up times.
    status : array-like
        0 or False: censored; 1 or True: the event; with competing risks 1, 2, ...: the causes.
    entry : array-like, optional
        Times of delayed entry.

    Returns
    -------
    numpy.ndarray
        A structured array with the fields ``event`` (bool with one type of event, else int32), ``time`` and, if given, ``entry``. Arrays of this form made by
        ``sksurv.util.Surv`` and ``comprisk.Surv`` are accepted by the estimators as well, and those packages accept this one.

    Examples
    --------
    >>> from survx.sklearn import make_outcome
    >>> make_outcome([5, 3, 8], [1, 0, 2])["event"].tolist()
    [1, 0, 2]
    """
    t = numeric_vector(time, "time")
    if not len(t) or not np.isfinite(t).all() or (t < 0).any():
        raise InvalidInputError("time must be non-negative finite numbers, one per subject")
    c = status_cause(status, "status", len(t))
    fields, columns = [("event", np.bool_ if c.max() <= 1 else np.int32), ("time", np.float64)], [c, t]
    if entry is not None:
        e = numeric_vector(entry, "entry")
        if len(e) != len(t) or not np.isfinite(e).all() or (e < 0).any() or (e >= t).any():
            raise InvalidInputError("entry must be non-negative numbers, one per subject, each smaller than the time of the subject")
        fields.append(("entry", np.float64))
        columns.append(e)
    y = np.empty(len(t), dtype=fields)
    for (name, _), v in zip(fields, columns):
        y[name] = v
    return y


def _outcome(y, n=None):
    """time, status and entry (or None) of a structured array."""
    said = "y must be the outcome as one structured array: y = make_outcome(time, status)"
    names = getattr(getattr(y, "dtype", None), "names", None)
    if not isinstance(y, np.ndarray) or y.ndim != 1 or not names:
        raise InvalidTypeError(said)
    low = {k.lower(): k for k in names}
    if "time" in low and ("event" in low or "status" in low):
        time, event = low["time"], low["event"] if "event" in low else low["status"]
    elif len(names) == 2 and y.dtype[0].kind == "b" and y.dtype[1].kind in "iuf":           # scikit-survival: the event first, any names
        event, time = names
    else:
        raise InvalidTypeError(f"{said}; the fields of the array given are {', '.join(names)}")
    if n is not None and len(y) != n:
        raise InvalidInputError(f"X has {n} rows but y has {len(y)}")
    return np.ascontiguousarray(numeric_vector(y[time], "time")), status_cause(y[event], "event"), np.ascontiguousarray(y[low["entry"]]) if "entry" in low else None


# ---------------------------------------------------------------------------------------------- the estimators
def _parameters(function, *own, without=()):
    """Gives a class the arguments of a function of the package as its parameters, with the same names and defaults, after those of the class itself."""
    def wrap(cls):
        left_out = {"formula", "data", "weights", *own, *without}
        given = [inspect.Parameter("formula", inspect.Parameter.POSITIONAL_OR_KEYWORD, default=None),
                 *(inspect.Parameter(k, inspect.Parameter.KEYWORD_ONLY, default=None) for k in own),
                 *(p.replace(kind=inspect.Parameter.KEYWORD_ONLY, default=None if isinstance(p.default, (Unset, UnsetInt)) else p.default)
                   for k, p in inspect.signature(function).parameters.items() if k not in left_out)]
        signature = inspect.Signature(given)

        def __init__(self, *args, **kwargs):
            bound = signature.bind(*args, **kwargs)
            bound.apply_defaults()
            self.__dict__.update(bound.arguments)
        __init__.__signature__ = signature.replace(parameters=[inspect.Parameter("self", inspect.Parameter.POSITIONAL_OR_KEYWORD), *given])
        cls.__init__, cls._function, cls._passed = __init__, staticmethod(function), tuple(p.name for p in given if p.name not in ("formula", *own))
        return cls
    return wrap


class _Survival(BaseEstimator):
    """What the estimators share."""

    # ---- X
    def _columns(self, X, reset):
        """X as a dict of columns by name; names and number of the columns are kept at the fit and compared afterwards."""
        if hasattr(X, "keys") and not hasattr(X, "columns"):
            raise InvalidTypeError("X must be a data frame (pandas or polars) or a two-dimensional array")
        frame = hasattr(X, "columns")
        if frame:
            names = [str(k) for k in X.columns]
            if not names or not len(X):
                raise InvalidInputError(f"X has {len(X)} rows and {len(names)} columns: at least one of each is needed")
            if len(set(names)) < len(names):
                raise InvalidInputError("X has two columns with the same name")
        else:
            X = check_array(X, dtype="numeric", estimator=self)
        _check_feature_names(self, X, reset=reset)
        _check_n_features(self, X, reset=reset)
        if not frame:
            names = [f"x{j}" for j in range(X.shape[1])] if reset or not hasattr(self, "feature_names_in_") else [str(k) for k in self.feature_names_in_]
            return {k: np.ascontiguousarray(X[:, j], dtype=np.float64) for j, k in enumerate(names)}
        taken = {TIME, STATUS, ENTRY} & set(names)
        if taken:
            raise InvalidInputError(f"X has a column named {min(taken)}, the name that the outcome gets; rename it")
        if reset and not hasattr(self, "feature_names_in_"):                       # names that are not texts, such as the numbers 0, 1, ... of a frame
            names = [f"x{k}" if k.isdigit() else k for k in names]
        elif not hasattr(self, "feature_names_in_"):
            names = list(self._names)
        d = {k: X[c] for k, c in zip(names, X.columns)}
        env = Env(d, train=False)
        for k in names:
            v = env.get(k)
            if np.asarray(row_na(v), dtype=bool).any() or isinstance(v, np.ndarray) and v.dtype.kind == "f" and not np.isfinite(v).all():
                raise InvalidInputError(f"X has missing or infinite values in the column {k}; remove these rows or fill them, for example with sklearn.impute.SimpleImputer in a pipeline")
        return d

    # ---- fit
    def _fit(self, X, y, sample_weight=None):
        d = self._columns(X, reset=True)
        self._names = tuple(d)
        n = n_rows(d)
        time, status, entry = _outcome(y, n)
        right = "." if self.formula is None else self.formula
        if not isinstance(right, str) or self.formula is not None and not right.lstrip().startswith("~"):
            raise InvalidInputError('formula must be None (all columns of X) or a one-sided formula such as "~ age + strata(site)"')
        horizon = getattr(self, "horizon", None)
        if horizon is not None:
            h = numeric_vector(np.atleast_1d(horizon), "horizon")
            if len(h) != 1 or not 0 < h[0] < math.inf:
                raise InvalidInputError("horizon must be one positive time, or None")
        columns = {**d, TIME: time, STATUS: status, **({} if entry is None else {ENTRY: entry})}
        given = {k: getattr(self, k) for k in self._passed}
        default = inspect.signature(self._function).parameters                       # None for these: the function chooses, as when the argument is not given
        given = {k: v for k, v in given.items() if v is not None or not isinstance(default[k].default, (Unset, UnsetInt))}
        if sample_weight is not None:
            given["weights"] = _weights(sample_weight, n)
        formula = f"Event({', '.join([TIME, STATUS, *([] if entry is None else [f'entry = {ENTRY}'])])}) ~ {right.lstrip().removeprefix('~')}"
        self.model_ = self._function(formula, columns, **given)
        self.horizon_ = float(_core.quantile(time, [0.5])[0]) if horizon is None else float(h[0])
        return self

    @property
    def _cause(self):
        cause = getattr(self, "cause", 1)
        return 1 if cause is None else cause

    # ---- predictions
    def predict(self, X):
        """The risk score of every row of X: a higher value means an earlier event.

        The predicted risk of the event (of the cause) by the time ``horizon_``; for a Cox model the linear predictor.
        """
        return self.predict_cumulative_incidence(X, [self.horizon_] if hasattr(self, "horizon_") else [1.0])[:, 0]

    def predict_cumulative_incidence(self, X, times):
        """The predicted risk of the event (of the cause) by every time: an array with one row per row of X and one column per time."""
        check_is_fitted(self, "model_")
        return predicted_risk(self.model_, self._columns(X, reset=False), _times(times), self._cause)

    def score(self, X, y, sample_weight=None):
        """Harrell's concordance index of ``predict(X)``, with competing risks that of Wolbers et al. (2009) for the cause; see :func:`cindex`."""
        return concordance_scorer()(self, X, y, sample_weight)

    @property
    def coef_(self):
        """The coefficients, one per column of X (for :class:`sklearn.feature_selection.SelectFromModel` and the like)."""
        check_is_fitted(self, "model_")
        c, names = self.model_.coef(), list(self.model_._frame.colnames)
        if isinstance(c, dict):                                       # the causes of csc()
            c = c[f"cause{self._cause}"]
        have = getattr(c, "names", None)
        if self.formula is not None or have is None or [k.strip("`") for k in names] != list(self._names):
            raise AttributeError("coef_ needs one coefficient for every column of X; with a formula, categorical columns or a whole penalty path use model_.coef()")
        place = {k: i for i, k in enumerate(have)}                    # directcif() writes the cause before the name
        return np.array([c.values[place[k] if k in place else place[f"{self._cause}:{k}"]] for k in names])


class _Weighted(_Survival):
    def fit(self, X, y, sample_weight=None):
        """Fits the model.

        X: a data frame (pandas or polars; text and categorical columns are factors) or a numeric array. y: the outcome of :func:`make_outcome`.
        sample_weight: case weights, one per row. Missing values are refused.
        """
        return self._fit(X, y, sample_weight)


class _OneEvent(_Weighted):
    def predict_survival(self, X, times):
        """The survival probability at every time: an array with one row per row of X and one column per time."""
        check_is_fitted(self, "model_")
        return np.asarray(self.model_.predict(self._columns(X, reset=False), times=_times(times), type="survival")).reshape(-1, len(_times(times)))


@_parameters(cox, without=("tt",))
class CoxSurvival(_OneEvent):
    """Cox proportional hazards regression as a scikit-learn estimator.

    Parameters
    ----------
    formula : str, optional
        The covariates as a one-sided formula on the columns of X, such as "~ age + ns(bmi, 3) + strata(site)"; None: all columns.
    ties, robust, max_iter, tol
        As in :func:`cox`.

    Attributes
    ----------
    model_ : CoxFit
        The fitted model with everything it offers: coefficient table, covariance, tests, residuals, figures.
    coef_, feature_names_in_, n_features_in_, horizon_
        Coefficients (one per column of X), names and number of the columns, median follow-up time.

    Examples
    --------
    >>> import numpy as np
    >>> from sklearn.model_selection import cross_val_score
    >>> from survx.sklearn import CoxSurvival, make_outcome
    >>> r = np.random.default_rng(1)
    >>> X = r.normal(size=(300, 3))
    >>> t, c = r.exponential(np.exp(-X[:, 0])), r.exponential(2, 300)
    >>> y = make_outcome(np.minimum(t, c), t <= c)
    >>> bool(cross_val_score(CoxSurvival(), X, y, cv=5).mean() > 0.65)
    True
    """

    def predict(self, X):
        """The linear predictor of every row of X: a higher value means an earlier event."""
        check_is_fitted(self, "model_")
        return np.asarray(self.model_.predict(self._columns(X, reset=False), type="lp"))


@_parameters(parsurv, "horizon")
class ParametricSurvival(_OneEvent):
    """Parametric survival regression (:func:`parsurv`) as a scikit-learn estimator.

    Parameters
    ----------
    formula : str, optional
        As for :class:`CoxSurvival`.
    horizon : float, optional
        The time of the risk that ``predict()`` returns; None: the median follow-up time of the training data.
    baseline, scale, df, knots, cuts, anc, robust, init, max_iter, tol
        As in :func:`parsurv`.

    Attributes
    ----------
    model_, coef_, feature_names_in_, n_features_in_, horizon_
        As for :class:`CoxSurvival`; ``model_`` is the :class:`ParSurvFit`.
    """


@_parameters(fg, "horizon")
class FineGraySurvival(_Weighted):
    """Fine-Gray regression (:func:`fg`) as a scikit-learn estimator.

    Parameters
    ----------
    formula, horizon
        As for :class:`ParametricSurvival`.
    cause, variance, max_iter, tol, B, rng, censoring_strata, entry_weights, censoring, truncation
        As in :func:`fg`; variance None: "robust", or "analytic" with delayed entry, as when it is not given to fg().

    Attributes
    ----------
    model_, coef_, feature_names_in_, n_features_in_, horizon_
        As for :class:`CoxSurvival`; ``model_`` is the :class:`FineGrayFit`.
    """


@_parameters(fg_path, "horizon")
class PenalizedFineGray(_Weighted):
    """Penalised Fine-Gray regression (:func:`fg_path`) as a scikit-learn estimator.

    The penalty is chosen inside ``fit()`` by ``select``: ``"bic"`` or cross-validation, which needs ``rng``. For a grid search over the penalty give one value
    as ``lambda_``.

    Parameters
    ----------
    formula, horizon
        As for :class:`ParametricSurvival`.
    cause, penalty, alpha, gamma, nu, lambda_, nlambda, lambda_min_ratio, penalty_factor, standardize, select, folds, rng, ...
        As in :func:`fg_path`.

    Attributes
    ----------
    model_, coef_, feature_names_in_, n_features_in_, horizon_
        As for :class:`CoxSurvival`; ``model_`` is the :class:`SurvXFGPath`, ``coef_`` the coefficients at the chosen penalty.
    """


@_parameters(rforest, "cause", "horizon", without=("id", "pseudo_time", "pseudo_cause", "class_rule", "ordinal_performance", "quantiles"))
class ForestSurvival(_Survival):
    """Random survival and competing-risks forests (:func:`rforest`) as a scikit-learn estimator.

    ``fit()`` needs ``rng``; there is no hidden seed. ``predict()`` and ``score()`` use all trees, so they are meant for rows that were not used for the fit; the
    out-of-bag predictions of the training data are those of ``model_.predict()``.

    Parameters
    ----------
    formula, horizon
        As for :class:`ParametricSurvival`.
    cause : int, optional
        The cause of the predicted risk, of ``feature_importances_`` and of ``score()``; None: 1.
    ntree, mtry, nodesize, splitrule, splitmethod, nsplit, sample, sample_fraction, threads, rng, ...
        As in :func:`rforest`.

    Attributes
    ----------
    model_ : SurvXForest
        The fitted forest with everything it offers.
    feature_importances_ : numpy.ndarray
        The permutation importance (:func:`importance`) of every column of X, computed when it is asked for.
    feature_names_in_, n_features_in_, horizon_
        As for :class:`CoxSurvival`.

    Examples
    --------
    >>> import numpy as np
    >>> from survx.sklearn import ForestSurvival, make_outcome
    >>> r = np.random.default_rng(1)
    >>> X = r.normal(size=(300, 3))
    >>> t = r.exponential(np.exp(-X[:, 0]))
    >>> forest = ForestSurvival(ntree=100, rng=1).fit(X, make_outcome(t, np.ones(300)))
    >>> int(forest.feature_importances_.argmax())
    0
    """

    fit = _Weighted.fit

    @property
    def coef_(self):
        raise AttributeError("a forest has no coefficients; feature_importances_ has the importance of every column")

    @property
    def feature_importances_(self):
        check_is_fitted(self, "model_")
        have = [k.strip("`") for k in self.model_.covariates]
        if have != list(self._names):
            raise AttributeError("feature_importances_ needs every column of X as one covariate; with a formula use survx.importance(model_)")
        t = importance(self.model_, type="permute")
        some = [i for i, o in enumerate(t["outcome"]) if self.model_.family != "competing" or str(o).endswith(f"cause {self._cause}")]
        place = {str(t["variable"][i]).strip("`"): i for i in some}
        return np.array([t["importance"][place[k]] for k in have])


@_parameters(csc, "cause", "horizon")
class CauseSpecificSurvival(_Survival):
    """Cause-specific hazard models of all causes (:func:`csc`) as a scikit-learn estimator.

    Parameters
    ----------
    formula, horizon
        As for :class:`ParametricSurvival`.
    cause : int, optional
        The cause of the predicted risk, of ``coef_`` and of ``score()``; None: 1.
    ties, product_limit, baseline, scale, df, knots, cuts, max_iter, tol, robust, cause_offset
        As in :func:`csc`.

    Attributes
    ----------
    model_, coef_, feature_names_in_, n_features_in_, horizon_
        As for :class:`CoxSurvival`; ``model_`` is the :class:`CSCFit` or :class:`ParCSCFit`.
    """
    def fit(self, X, y):
        """Fits the models. X, y: as for :class:`CoxSurvival`; case weights are not available in :func:`csc`."""
        return self._fit(X, y)


@_parameters(directcif, "horizon")
class DirectCIFSurvival(_Weighted):
    """Direct parametric regression of the cumulative incidence (:func:`directcif`) as a scikit-learn estimator.

    Parameters
    ----------
    formula, horizon
        As for :class:`ParametricSurvival`.
    cause, baseline, link, estimation, cond, timing, ...
        As in :func:`directcif` (entry_weights None: "zhang"); ``cause`` is also the cause of the predicted risk, of ``coef_`` and of ``score()``.

    Attributes
    ----------
    model_, coef_, feature_names_in_, n_features_in_, horizon_
        As for :class:`CoxSurvival`; ``model_`` is the :class:`DirectCIFFit`.
    """

def _weights(w, n):
    w = numeric_vector(w, "sample_weight")
    if len(w) != n:
        raise InvalidInputError(f"sample_weight has {len(w)} values but X has {n} rows")
    return w


def _times(times):
    t = numeric_vector(np.atleast_1d(times) if np.isscalar(times) else times, "times")
    if not len(t) or not np.isfinite(t).all() or (t < 0).any():
        raise InvalidInputError("times must be non-negative finite numbers")
    return np.ascontiguousarray(t)


# ---------------------------------------------------------------------------------------------- scorers
def cumulative_incidence(estimator, X, times):
    """The predicted risk of the event by every time, also for a fitted pipeline or grid search, which do not pass on ``predict_cumulative_incidence``.

    Parameters
    ----------
    estimator : estimator
        One of the estimators of this module, a :class:`sklearn.pipeline.Pipeline` that ends in one, or a fitted search over them.
    X : data frame or array
        The rows to predict.
    times : array-like
        Times of the risks.

    Returns
    -------
    numpy.ndarray
        One row per row of X and one column per time.
    """
    last = estimator
    while True:
        if isinstance(last, Pipeline):
            check_is_fitted(last)
            X = last[:-1].transform(X) if len(last) > 1 else X
            last = last[-1]
        elif hasattr(last, "best_estimator_"):
            last = last.best_estimator_
        else:
            break
    if not hasattr(last, "predict_cumulative_incidence"):
        raise InvalidTypeError(f"an object of class '{type(last).__name__}' gives no predicted risk at chosen times; use an estimator of survx.sklearn, a pipeline that ends in one, or a "
                               "fitted search over them")
    return last.predict_cumulative_incidence(X, times)


def _last(estimator):
    while isinstance(estimator, Pipeline) or hasattr(estimator, "best_estimator_"):
        estimator = estimator[-1] if isinstance(estimator, Pipeline) else estimator.best_estimator_
    return estimator


class _Scorer:
    """A scorer for the argument scoring of scikit-learn: scorer(estimator, X, y); a larger value is better."""

    def __init__(self, kind, **settings):
        self.kind, self.settings = kind, settings

    def __repr__(self):
        return f"{self.kind}({', '.join(f'{k}={v!r}' for k, v in self.settings.items())})"

    def __call__(self, estimator, X, y, sample_weight=None):
        s, (time, status, entry) = self.settings, _outcome(y)
        if entry is not None and (entry > 0).any():
            raise InvalidInputError(f"{self.kind}(): these measures from time 0 cannot take delayed entry into account; use survx.assess(estimator.model_, data = , landmark = s)")
        w = None if sample_weight is None else _weights(sample_weight, len(time))
        cause = s.get("cause") or getattr(_last(estimator), "_cause", 1)
        if self.kind == "concordance_scorer":
            return cindex(np.asarray(estimator.predict(X)), time=time, status=status, cause=cause, method=s["method"], tau=s["tau"], weights=w).concordance
        risk = cumulative_incidence(estimator, X, s["times"] if "times" in s else [s["time"]])
        if self.kind == "integrated_brier_scorer":
            row = _evaluate.integrated(time, status, [risk], s["times"], cause, weights=w)[0][0]
            return float(row[_evaluate.IBS_COLS.index("ipa")]) if s["ipa"] else _ew.ew(_ew.NEG, float(row[0]))
        if self.kind == "brier_scorer":
            r = brier_score(time, status, risk[:, 0], s["time"], cause=cause, weights=w)
            return float(r["ipa"]) if s["ipa"] else _ew.ew(_ew.NEG, float(r["brier"]))
        return float(auc_t(time, status, risk[:, 0], s["time"], cause=cause, weights=w))


def _checked_time(time):
    t = _times(time)
    if len(t) != 1 or t[0] <= 0:
        raise InvalidInputError("time must be one positive time")
    return float(t[0])


def _checked_cause(cause):
    if cause is None:
        return None
    k = numeric_vector(np.atleast_1d(cause), "cause")
    if len(k) != 1 or not k[0] >= 1 or not float(k[0]).is_integer():
        raise InvalidInputError("cause must be a whole number, 1 or larger, or None")
    return int(k[0])


def _flag(v, name):
    if not isinstance(v, (bool, np.bool_)):
        raise InvalidTypeError(f"{name} must be True or False")
    return bool(v)


def concordance_scorer(method="harrell", tau=math.inf, cause=None):
    """Scorer: the concordance index of ``predict(X)``. method, tau: as in :func:`cindex`; cause: None: that of the estimator."""
    if method not in ("harrell", "uno"):
        raise InvalidInputError('method must be "harrell" or "uno"')
    limit = numeric_vector(np.atleast_1d(tau), "tau")
    if len(limit) != 1 or not limit[0] > 0:
        raise InvalidInputError("tau must be one positive time")
    return _Scorer("concordance_scorer", method=method, tau=float(limit[0]), cause=_checked_cause(cause))


def brier_scorer(time, ipa=False, cause=None):
    """Scorer: minus the Brier score at a time, or with ``ipa=True`` the index of prediction accuracy; see :func:`brier_score`. cause: None: that of the
    estimator. The censoring weights are estimated from the rows that are scored."""
    return _Scorer("brier_scorer", time=_checked_time(time), ipa=_flag(ipa, "ipa"), cause=_checked_cause(cause))


def integrated_brier_scorer(times, ipa=False, cause=None):
    """Scorer: minus the integrated Brier score over the times, as ``ibs`` of :func:`compare_models`, or with ``ipa=True`` its index of prediction accuracy."""
    t = np.unique(_times(times))
    if len(t) < 2 or t[0] <= 0:
        raise InvalidInputError("times must be at least two different positive times")
    return _Scorer("integrated_brier_scorer", times=t, ipa=_flag(ipa, "ipa"), cause=_checked_cause(cause))


def auc_scorer(time, cause=None):
    """Scorer: the area under the ROC curve at a time; see :func:`auc_t`. cause: None: that of the estimator."""
    return _Scorer("auc_scorer", time=_checked_time(time), cause=_checked_cause(cause))
