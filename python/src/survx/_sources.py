"""The sources that assess() evaluates: which objects are accepted, their predicted risks and scores, the outcome of the evaluated subjects (the .assess_*
functions of r/R/zzc-assess.R, .sx_window_risk and .sx_fg_all_causes of r/R/compare.R)."""
import inspect
import math

import numpy as np

from . import _core, _ew
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, warn
from ._rvalues import column_names
from ._evaluate import shown, text
from ._formula import sx_new_offset, sx_new_x
from ._models import own_cause
from ._result import Generics
from ._reval import Env, evaluate
from ._risk import MODELS, Rows, complete, outcome, predicted_risk, pseudo_survival, refuse, risk_forest
from ._rlang import Call, call_name
from ._validate import _is_pandas_categorical, numeric_vector, status_cause
from .risk_input import SurvXRisk, _registered
from .binreg import BinRegFit
from .coherent import cif_coherent
from .cox import CoxFit
from .csc import CSCFit, ParCSCFit
from .directcif import DirectCIFFit
from .finegray import FineGrayFit
from .pseudo import PseudoGLMFit
from .results import Columns
from .rforest import SurvXForest

HELP = ("\n  To evaluate it give its predicted risks yourself, in one of these ways:\n"
        "  - risk_input(matrix, times=...): a matrix with one row per subject and one column per time, the probability that the event\n"
        "    (competing risks: the cumulative incidence of the cause) has occurred by that time;\n"
        "  - predict=function(object, newdata, times, cause): a function that returns that matrix from the model;\n"
        "  - for a model that gives only a linear predictor or a score (xgboost, a survival SVM, statsmodels PHReg, ...): put the score of the training and of the\n"
        "    evaluation subjects in a column lp, fit cox(\"Event(time, status) ~ lp\", data) to the training data (fg() or csc() with competing risks) and give that fit;\n"
        "    for the ranking alone use cindex(score, time, status) or roc_curve().")

# results that predict no risk for each subject: class -> (function, reason and way out)
_CURVES = {"KMFit": "km", "AJFit": "aj", "LandmarkFit": "landmark", "RMTLFit": "rmtl"}
_OTHER = {
    "SurvXMultiROC": ("roc_multiclass", "an analysis of an outcome with several classes, not a prediction of a time to an event"),
    "SurvXROCReg": ("roc_reg", "a description of the accuracy of a marker, not a prediction for each subject: use a model or the marker itself"),
    "SurvXCausalForest": ("causal_forest", "a model of the effect of a treatment, not of the risk of an event: assess() a regression model or rforest()"),
    "TimeEffects": ("time_effects", "a description of how the effects of a fitted model change with time: assess() the model it was made from"),
    "SurvXSeparable": ("separable_effects", "population-average cumulative incidences under the four combinations of the treatment components, not a prediction for each subject"),
    "AdjustedRisk": ("adjusted_risk", "a population-average risk under each treatment, not a prediction for each subject: assess() the outcome model it used"),
    "HazardFit": ("hazard_np", "a smoothed hazard curve, not a prediction for each subject"),
    "TurnbullFit": ("turnbull", "an estimator for interval-censored data: the outcome of assess() is an exact time and status"),
    "PHTest": ("ph_test", "a test of proportional hazards: assess() the model that was tested"),
    "ModelComparison": ("compare_models", "a table of comparisons: give the models themselves, in a dict by name"),
    "ModelScan": ("model_scan", "a table of comparisons: give the models themselves, in a dict by name"),
    "FitSummary": ("summary", "a table of estimates: give the model itself"),
    "RiskAssessment": ("assess", "an assessment already made: give the models or risk_input() objects"),
    "SurvXROC": ("roc_curve", "an ROC analysis already made: give the models, risk_input() objects or markers"),
    "SurvXConcordance": ("cindex", "a measure already computed: give the model or its risks"),
    "DecisionCurve": ("decision_curve", "a measure already computed: give the model or its risks"),
    "SurvXSeparable": ("separable_effects", "population-average cumulative incidences under the four combinations of the treatment components, not a prediction for each subject"),
    "SurvXPower": ("sample_size_surv", "a sample size or power calculation, not a prediction"),
    "SurvXSim": ("sim_surv", "simulated data with their truth, not a fitted model: fit a model to x.data and give the fit, with data= the same or a new simulated data set"),
    "SurvXSimDescription": ("sim_describe", "a description of a simulation, not a prediction"),
    "SurvXSimStudy": ("sim_study", "a summary of repeated simulations, not a prediction"),
    "LinkTest": ("link_test", "a test of the link of a model: assess() the model that was tested"),
    "CumResidTest": ("cum_resid_test", "a test of the fit of a model: assess() the model that was tested"),
    "SurvXGSDesign": ("gs_design", "the design of a trial, not a prediction"), "SurvXAdaptiveDesign": ("adaptive_design", "the design of a trial, not a prediction"),
    "SurvXAdaptiveAnalysis": ("adaptive_analysis", "the analysis of a trial, not a prediction for each subject"),
    "SurvXCoherentCIF": ("cif_coherent", "adjusted incidences of the subjects given to it, not a model that predicts for new data: assess() the separate fits, or give the coherent "
                                         "incidences of the evaluation subjects as risk_input(matrix, times=...)"),
    "SurvXTermValue": ("term_value", "a table of the change of fit, prediction and estimates when a term is changed, not a prediction: assess() the model itself, or the model without "
                                     "the term (x.model_call shows how it was called)"),
    "SurvXModelGuide": ("model_guide", "a table of recommendations for a question, not a model or a prediction: fit the model it recommends and assess() that (x.model_call shows how the "
                                       "guide was called)"),
    "SurvXPredictiveBound": ("predictive_bound", "a time below which the event does not occur with a stated probability, not a risk: assess() the model it is built on (x.fit); the "
                                                 "coverage of the bound is checked on new subjects with x.predict(newdata)")}


def is_supermodel(x):
    return getattr(x, "_landmark", None) == "supermodel"


def rows_of(data, rows):
    """Some rows of the data, in the kind of data that the user gave."""
    if data is None:
        return None
    if hasattr(data, "iloc"):
        return data.iloc[rows].reset_index(drop=True)
    if type(data).__module__.split(".")[0] == "polars":
        return data[rows]
    if isinstance(data, Columns):
        return data.take(rows)
    if isinstance(data, dict):
        return {k: (v.iloc[rows].reset_index(drop=True) if hasattr(v, "iloc") else v[rows] if hasattr(v, "categories") else np.asarray(v)[rows]) for k, v in data.items()}
    return Rows(data, rows)


def n_rows(data):
    return len(data[column_names(data)[0]])


def column(v, data, what):
    """A vector, or the column of the data with this name."""
    if not isinstance(v, str):
        return v
    if data is None or v not in [str(k) for k in column_names(data)]:
        raise InvalidInputError(f"{what} = '{v}' is not a column of data" + (" (no data was given)" if data is None else ""))
    return data[v]


def cases(outcome, data, missing=False):
    """1 for a case and 0 for a control. missing: whether a missing value is given back as -1 instead of refused."""
    v = column(outcome, data, "outcome")
    said = "outcome must be binary: 0/1, logical or a categorical with two levels (the second level is the case)"
    if _is_pandas_categorical(v):
        codes = np.asarray(v.cat.codes if hasattr(v, "cat") else v.codes, dtype=np.int32)
        if (codes < 0).any() and not missing:
            raise InvalidInputError("outcome has missing values")
        if len(v.cat.categories if hasattr(v, "cat") else v.categories) != 2:
            raise InvalidInputError(said)
        return codes
    try:
        y = numeric_vector(v, "outcome", allow_bool=True)
    except (TypeError, ValueError):
        raise InvalidTypeError(said) from None
    lost = np.isnan(y)
    if lost.any() and not missing:
        raise InvalidInputError("outcome has missing values")
    if not np.isin(y[~lost], (0, 1)).all():
        raise InvalidInputError(said)
    return np.where(lost, -1, y).astype(np.int32)


def call_named(f, *objects, **args):
    """Calls a function of the user with the arguments that it names."""
    try:
        known = inspect.signature(f).parameters.values()
    except (TypeError, ValueError):                              # written in C, without a signature
        return f(*objects, **args)
    if not any(p.kind is p.VAR_KEYWORD for p in known):
        names = [p.name for p in known if p.kind in (p.POSITIONAL_OR_KEYWORD, p.KEYWORD_ONLY)]
        strange = [p.name for i, p in enumerate(known) if i >= len(objects) and p.default is p.empty and p.kind in (p.POSITIONAL_OR_KEYWORD, p.KEYWORD_ONLY, p.POSITIONAL_ONLY)
                   and p.name not in args]
        if strange:
            raise InvalidInputError(f"its argument{'s' if len(strange) > 1 else ''} {', '.join(strange)} cannot be filled in; the names of the arguments after the object are {', '.join(args)}")
        args = {k: v for k, v in args.items() if k in names}
    return f(*objects, **args)


# ---------------------------------------------------------------------------------------------- the sources
def _is_table(v):
    return isinstance(v, (int, float, np.number, np.ndarray)) or hasattr(v, "columns") or hasattr(v, "to_numpy")


def _is_source(v):
    return v is not None and not isinstance(v, (bool, np.bool_, str, bytes, dict, list, tuple, set)) and not _is_table(v)


def sources(x, landmark):
    """The sources by name; a source without a name has that of its class."""
    if isinstance(x, SurvXRisk) or isinstance(x, Generics) and not isinstance(x, dict) or _is_source(x):
        x = [x]
    named = isinstance(x, dict) and not isinstance(x, Generics)
    if not (named or isinstance(x, (list, tuple))) or not len(x):
        raise InvalidTypeError("x must be a fitted model, a risk_input() object, or a dict or list of them")
    names, items = ([str(k) for k in x], list(x.values())) if named else ([""] * len(x), list(x))
    for i, v in enumerate(items, 1):
        if _is_table(v) and not isinstance(v, Generics):
            raise InvalidTypeError(f"element {i} of x is a table or vector of numbers: it needs its times, wrap it with risk_input(risk, times=...), or give outcome= for a binary outcome without time")
        if not isinstance(v, Generics) and not _is_source(v):
            raise InvalidTypeError(f"element {i} of x is neither a fitted model nor a risk_input() object (it is of class '{type(v).__name__}')")
    for i, v in enumerate(items, 1):
        _refuse(v, i, landmark)
    for i, (k, v) in enumerate(zip(names, items)):
        if not k:
            many = f" {i + 1}" if len(items) > 1 else ""
            names[i] = (f"risk {i + 1}" if v.label == "risk" else v.label) if isinstance(v, SurvXRisk) else (getattr(v, "_r_class", None) or type(v).__name__) + many
    if len(set(names)) < len(names):
        raise InvalidInputError("the sources need different names (give a dict)")
    return dict(zip(names, items))


def _refuse(x, i, landmark):
    """Results of this package that cannot be evaluated, each with the reason and the way out."""
    if not isinstance(x, Generics) or isinstance(x, SurvXRisk):
        return
    kind = x._r_class

    def what(fn):
        return f"element {i} of x is the result of {fn}(), of class '{kind}'"
    if landmark is None and is_supermodel(x):
        raise InvalidInputError(f"{what('landmark')}, a landmark supermodel: it predicts the risk in the window after a landmark s for subjects still event-free at s, so it cannot be "
                                "scored against the outcome of the whole follow-up. Evaluate it at one landmark with assess(fit, time=..., status=..., data=..., landmark=s): the subjects "
                                "still at risk at s are kept and the time is counted from s")
    if kind in _CURVES:
        raise InvalidInputError(f"{what(_CURVES[kind])}, which is an estimator of curves by group and predicts no risk for each subject. To evaluate a prediction rule give a regression "
                                "model (cox, fg, csc, directcif, ...) or risk_input(matrix, times=...)")
    if kind in _OTHER:
        raise InvalidInputError(f"{what(_OTHER[kind][0])}, {_OTHER[kind][1]}")
    risk_forest(x, f"element {i} of x: ")
    if not isinstance(x, MODELS):
        raise InvalidInputError(f"element {i} of x is an object of class '{type(x).__name__}', which predicts no risk for each subject; give a regression model (cox, fg, csc, directcif, "
                                "...) or risk_input(matrix, times=...)")


def by_source(v, names, what, ok):
    """predict=, score= and fit=: None, one value for every source, or a dict with the names of the sources."""
    if v is None:
        return dict.fromkeys(names)
    if isinstance(v, dict):
        wrong = [str(k) for k in v if k not in names]
        if wrong or not v:
            raise InvalidInputError(f"{what} = has the names {', '.join(wrong)} which are not sources of x ({', '.join(names)})")
        for k, f in v.items():
            if not ok(f):
                raise InvalidTypeError(f"{what} = for '{k}' has the wrong type")
        return {**dict.fromkeys(names), **v}
    if not ok(v):
        kind = {"predict": "a function(object, newdata, times, cause) returning a matrix of risks", "score": "a numeric vector (one score per subject) or a function(object, newdata)",
                "fit": "a function(data) that fits the model to a training set"}[what]
        raise InvalidTypeError(f"{what} = must be {kind}, or a dict of them with the names of the sources")
    if not callable(v) and len(names) > 1:
        raise InvalidInputError(f"score = is one vector but there are {len(names)} sources: give a dict with the names of the sources")
    return dict.fromkeys(names, v)


# ---------------------------------------------------------------------------------------------- the outcome
def _status(s, n):
    if _is_pandas_categorical(s):                                # the first level is censoring, the others are the causes, as in Event()
        codes = np.asarray(s.cat.codes if hasattr(s, "cat") else s.codes, dtype=np.int32)
        if len(codes) != n:
            raise InvalidInputError(f"time has {n} values but status has {len(codes)}")
        if (codes < 0).any():
            raise InvalidInputError("status must not have missing values")
        return codes
    a = np.asarray(s.to_numpy() if hasattr(s, "to_numpy") else s)
    if a.dtype.kind in "US" or a.dtype.kind == "O" and any(isinstance(v, str) for v in a.reshape(-1)):
        raise InvalidTypeError("status is a character vector: use 0 = censored, 1, 2, ... = the causes, or a categorical whose first category means censored")
    if a.ndim == 1 and len(a) != n:
        raise InvalidInputError(f"time has {n} values but status has {len(a)}")
    return status_cause(s, "status", n)


def subjects(named, time, status, data, drop=False):
    """The outcome of the evaluated subjects, their data, how many were left out for missing values, and their entry times."""
    models, d, left = [m for m in named.values() if isinstance(m, MODELS)], data, 0
    if time is not None and status is not None:
        tm = numeric_vector(column(time, data, "time"), "time")
        if not len(tm) or not np.isfinite(tm).all() or (tm < 0).any():
            raise InvalidInputError("time must be non-negative finite numbers (one per subject)")
        c = _status(column(status, data, "status"), len(tm))
        if len(c) and set(np.unique(c).tolist()) == {1, 2}:
            warn("status has no 0, so no subject is censored and 1 and 2 are read as two causes; if 1 means censored and 2 means the event (a coding of some programs), give status - 1")
        if d is not None and n_rows(d) != len(tm):
            raise InvalidInputError(f"data has {n_rows(d)} rows but time has {len(tm)} values")
        if drop and d is not None and len(models) == len(named):                       # as with the outcome of the model: missing covariates are left out
            keep = complete(models, d, response=False)
            if keep is not None and not keep.any():
                raise InvalidInputError("every row of data has a missing value in a variable of the models")
            left = 0 if keep is None else int(np.count_nonzero(~keep))
            if left:
                tm, c, d = tm[keep], c[keep], rows_of(d, np.flatnonzero(keep))
    elif time is not None or status is not None:
        raise InvalidInputError("give both time and status (or neither, with a fitted model)")
    elif not models:
        raise InvalidInputError("give time and status (time = , status = ): risk_input() objects and models of other packages do not carry the outcome that is evaluated against")
    else:
        if d is None:
            d = models[0]._data
            if d is None:
                raise InvalidInputError("the data of the fit could not be found: give the data to evaluate on (newdata = of cindex(), data = of assess())")
        keep = complete(models, d)
        if not keep.any():
            raise InvalidInputError("every row of data has a missing value in a variable of the models")
        left = int(np.count_nonzero(~keep))
        d = rows_of(d, np.flatnonzero(keep)) if left else d
        tm, c = outcome("assess", models[0], d, entry_ok=True)
    return np.ascontiguousarray(tm), np.ascontiguousarray(c, dtype=np.int32), d, left, _entry(models, d, len(tm))


def _entry(models, d, n):
    """The entry times by the formula of the first model written Event(time, status, entry); None without delayed entry."""
    for m in models:
        if is_supermodel(m):
            continue
        node = m.terms.variables[0]
        if not isinstance(node, Call) or call_name(node) != "Event":
            continue
        free = [a for a, k in zip(node.args, node.names) if k is None]
        given = dict(zip([k for k in ("time", "status", "entry") if k not in node.names], free), **{k: a for a, k in zip(node.args, node.names) if k})
        if "entry" not in given:
            continue
        try:
            v = np.asarray(evaluate(given["entry"], Env(d, train=False)), dtype=np.float64)
        except (SurvXError, TypeError, ValueError):
            return None
        return np.ascontiguousarray(v) if v.shape == (n,) and np.isfinite(v).all() and _core.reduce(_core.MAX, v) > 0 else None
    return None


# ---------------------------------------------------------------------------------------------- predicted risks
def _limits(r):
    return _core.reduce(_core.MIN, r.reshape(-1)), _core.reduce(_core.MAX, r.reshape(-1))


def checked(r, n, times, name):
    """The predictions as a matrix of probabilities with one row per subject and one column per time; a wrong shape or meaning is named with the remedy."""
    nt, name = len(times), f"{name}: " if name else ""
    try:
        a = np.asarray(r.to_numpy() if hasattr(r, "to_numpy") else r)
        if a.dtype.kind == "O":
            a = a.astype(np.float64)
        if a.dtype.kind not in "iuf" or a.ndim not in (1, 2):
            raise TypeError
    except (TypeError, ValueError):
        raise InvalidTypeError(f"{name}the predictions are not a numeric matrix (got {type(r).__name__}); they must have one row per subject and one column per time") from None
    a = a.astype(np.float64)
    if a.ndim == 1:
        if nt != 1:
            raise InvalidInputError(f"{name}the predictions are a vector of {len(a)} values but there are {nt} times; give a matrix with one column per time")
        a = a.reshape(-1, 1)
    if a.shape != (n, nt):
        raise InvalidInputError(f"{name}the predictions are a {a.shape[0]} x {a.shape[1]} matrix but {n} subjects x {nt} times ({shown(times)}) are needed: rows are subjects in the "
                                "order of the data, columns the times" + ("; it looks transposed: give matrix.T" if a.shape == (nt, n) else
                                   "; for a model whose own predict() gives something else, supply predict = a function of (object, newdata, times)"))
    lost = int(np.count_nonzero(~np.isfinite(a)))
    if lost:
        raise InvalidInputError(f"{name}{lost} predictions are missing or not finite; remove or impute them (a model may refuse rows with missing covariates)")
    low, high = _limits(a)
    if low < 0 or high > 1:
        raise InvalidInputError(f"{name}the predictions are not probabilities (range {text(low)} to {text(high)}); give the risk of the event by each time")
    if nt > 1:
        mean = [_core.reduce(_core.MEAN, v) for v in a.T]
        # survival probabilities: the average falls at every time and no subject has a higher value at the last time than at the first
        if all(b < a_ for a_, b in zip(mean, mean[1:])) and not (a[:, -1] > a[:, 0]).any():
            warn(f"{name}the average prediction decreases with time, which a risk (cumulative incidence) cannot do; these look like survival probabilities. If so give 1 - survival "
                 "(risk_input(1 - S, times=...), or predict=lambda ...: 1 - ...)")
    return a


def _for_cause(x, cause, name, what):
    if x.cause != cause:
        raise InvalidInputError(f"{name}: the {what} is for cause {x.cause} but cause = {cause} is evaluated")


def _one_horizon(x, times, name, tail):
    if len(times) != 1 or not math.isclose(times[0], x.horizon, rel_tol=1.5e-8):
        raise InvalidInputError(f"{name}: a direct binomial {tail(text(x.horizon))}")


def _own_risk(x, d, times, cause, name, landmark):
    """The risks of a model of this package: those whose predict() needs other arguments first."""
    if landmark is not None and is_supermodel(x):
        if not isinstance(x, CSCFit):
            _for_cause(x, cause, name, "landmark model")
        if isinstance(x, BinRegFit):
            _one_horizon(x, times, name, lambda h: f"landmark model gives the risk in one window, {h} after the landmark; evaluate it with times = {h}")
            return np.asarray(x.predict(d, landmark, type="risk"))
        return np.asarray(x.predict(d, landmark, times=times, **({"cause": cause} if isinstance(x, CSCFit) else {})))
    if isinstance(x, BinRegFit):
        _for_cause(x, cause, name, "direct binomial model")
        _one_horizon(x, times, name, lambda h: f"model (cifreg_binom) models the risk at one time, {h}; evaluate it with times = {h} (it gives no risk at {shown(times)})")
        return np.asarray(x.predict(d, type="risk"))
    if isinstance(x, PseudoGLMFit):
        if x.type in ("rmst", "rmtl"):
            raise InvalidInputError(f'{name}: a pseudo-observation model of type "{x.type}" predicts a restricted mean time, not a probability: assess() evaluates predicted risks. Fit '
                                    'type = "cuminc" or "survival", or use another model')
        miss = [t for t in times.tolist() if t not in np.atleast_1d(x.times).tolist()]
        if miss:
            raise InvalidInputError(f"{name}: a pseudo-observation model gives the risk only at the times of its fit ({shown(x.times)}); evaluate it with times = those times (no risk at "
                                    f"{shown(miss)})")
        if x.type == "survival":
            pseudo_survival(x, f"{name}: ")
        if x.type == "cuminc":
            _for_cause(x, cause, name, "pseudo-observation model")
        r = np.asarray(x.predict(d, times=times), dtype=np.float64).reshape(-1, len(times))
        low, high = _limits(r) if np.isfinite(r).all() else (-1.0, math.nan)
        if low < 0 or high > 1:
            raise InvalidInputError(f'{name}: the pseudo-observation model with link "{x.link}" predicts values outside [0, 1] (range {text(low)} to {text(high)}), which are not '
                                    'probabilities and are not clipped; refit it with link = "logit", "cloglog" or "log"')
        return _ew.ew(_ew.COMPLEMENT, r.reshape(-1)).reshape(r.shape) if x.type == "survival" else r
    return predicted_risk(x, d, times, cause)


def _frame(d):
    import pandas as pd
    return d if hasattr(d, "columns") and hasattr(d, "keys") else pd.DataFrame({k: d[k] for k in column_names(d)})


def takes_times(f):
    """The method has an argument times (or takes any argument): a prediction without a time is a class, a linear predictor or a probability of another outcome."""
    try:
        known = inspect.signature(f).parameters.values()
    except (TypeError, ValueError):
        return False
    return any(p.name == "times" or p.kind is p.VAR_KEYWORD for p in known)


def foreign_risk(x, d, times, cause):
    """The risks of a fitted model that is not of this package, as assess(), compare_models() and model_scan() read it: by the function registered with
    assess_register(); one minus the survival function that lifelines (predict_survival_function(data, times)) and scikit-survival (predict_survival_function(X),
    step functions) give; by a method predict(newdata, times, cause) that gives the risk."""
    entry = _registered(x)
    if entry is not None:
        return call_named(entry["predict"], x, newdata=d, times=times, cause=cause)
    f, own = getattr(x, "predict_survival_function", None), getattr(x, "predict", None)
    if callable(f):
        frame = _frame(d)
        if "times" in inspect.signature(f).parameters:
            S = f(frame, times=times)
            at = getattr(S, "index", None)
            if at is not None and len(at) != len(times):                                  # AalenAdditiveFitter gives the times of its own grid
                at = np.ascontiguousarray(at, dtype=np.float64)
                S = np.array([_core.step_at(at, np.ascontiguousarray(v, dtype=np.float64), times, 1.0) for v in np.asarray(S, dtype=np.float64).T])
            else:
                S = np.asarray(S, dtype=np.float64).T
        else:
            columns = getattr(x, "feature_names_in_", None)
            if columns is None:
                raise InvalidInputError("the model does not hold the names of its columns, so that they cannot be found in the data")
            S = np.array([_core.step_at(s.x, s.y, times, 1.0) for s in f(frame[list(columns)])])
        return _ew.ew(_ew.COMPLEMENT, S.reshape(-1)).reshape(S.shape)
    if callable(own) and takes_times(own):
        return call_named(own, d, times=times, cause=cause)
    raise InvalidTypeError(f"it has no method predict(newdata, times, cause) that gives the risk at given times, and no method predict_survival_function()")


def _foreign_risk(x, d, times, cause, name):
    try:
        return foreign_risk(x, d, times, cause)
    except InvalidTypeError as e:
        raise InvalidTypeError(f"{name}: assess() could not get predicted risks from a model of class '{type(x).__name__}': {str(e).rstrip('.')}.{HELP}") from None
    except Exception as e:
        raise InvalidInputError(f"{name}: assess() could not get predicted risks from a model of class '{type(x).__name__}': {str(e).rstrip('.')}.{HELP}") from e


def risk_of(x, d, times, cause, n, name, own=None, landmark=None, keep=None, n_all=None, K=1, others=None):
    """The predicted risks of one source: one row per evaluated subject and one column per time. own: the function given in predict=."""
    if isinstance(x, SurvXRisk):
        j = [int(np.flatnonzero(x.times == t)[0]) if (x.times == t).any() else -1 for t in times]
        if -1 in j:
            raise InvalidInputError(f"{name}: no predicted risk at time {shown([t for t, k in zip(times, j) if k < 0])}; its times are {shown(x.times)}")
        r = x.risk[:, j]
        if landmark is not None and x.n == n_all and n_all != n:                    # given for every subject: those at risk at the landmark
            return r[keep]
        if x.n != n:
            raise InvalidInputError(f"{name}: {x.n} predicted risks but {n} subjects in the outcome" + ("" if landmark is None else
                                    f" (the {n} still at risk at the landmark {text(landmark)}; {n_all} in the data: give the risks of either set)"))
        return checked(r, n, times, name)
    if d is None:
        raise InvalidInputError(f"{name}: give data to predict for (data = )")
    entry = _registered(x) if own is None else None
    if landmark is not None and own is None and not is_supermodel(x):
        if not isinstance(x, MODELS) or entry is not None:
            raise InvalidInputError(f"{name}: a model of the whole follow-up gives the risk from time 0, not the risk in the window after the landmark {text(landmark)} of subjects still at "
                                    "risk. Give a landmark supermodel (landmark(..., model=...), fitted on stacked landmark data), the conditional risks as risk_input(), or "
                                    "predict=function(object, newdata, times, cause) for the window")
        try:
            return checked(window_risk(x, d, times, cause, landmark, K, others), n, times, name)
        except SurvXError as e:
            raise InvalidInputError(f"{name}: {e}") from None
    f, where = (own, "the function given in predict =") if own is not None else (entry and entry["predict"], f"the function registered with assess_register() for class '{type(x).__name__}'")
    if f:
        try:
            r = call_named(f, x, newdata=d, times=times, cause=cause)
        except Exception as e:
            raise InvalidInputError(f"{name}: {where} failed: {e}") from e
    else:
        r = _own_risk(x, d, times, cause, name, landmark) if isinstance(x, MODELS) else _foreign_risk(x, d, times, cause, name)
    return checked(r, n, times, name)


# ---------------------------------------------------------------------------------------------- the window after a landmark
def _same(a, b):
    return a.shape == b.shape and np.allclose(a, b, rtol=1e-8, atol=1e-12)


def all_causes(fit, K, candidates, name):
    """The fg() fits of the causes 1 to K: the fit again with the other causes, on the first of the data sets on which it gives the model back."""
    fn, formula, args = fit._call
    for data in candidates:
        if data is None:
            continue
        try:
            own, few = fn(formula, data, **args), rows_of(data, np.arange(min(5, n_rows(data))))
            at = float(fit.time[int(np.argmax(fit.time))])
            if not (_same(own.time, fit.time) and np.array_equal(own.status, fit.status) and _same(own.coefficients.values, fit.coefficients.values)
                    and np.allclose(np.asarray(own.predict(few, times=at)), np.asarray(fit.predict(few, times=at)), rtol=1e-8, equal_nan=True)):
                continue
        except SurvXError:
            continue
        fits = []
        for k in range(1, K + 1):
            try:
                fits.append(fit if k == fit.cause else fn(formula, data, **{**args, "cause": k}))
            except SurvXError as e:
                raise InvalidInputError(f"{name}: landmark: the fg() model of cause {k}, needed for the risk of being event-free, could not be fitted ({e}); use csc() or directcif()") from None
        return fits
    raise InvalidInputError(f"{name}: landmark: the fg() models of the other causes have to be fitted on the data of the model, and fitting its stored call again does not give the model back "
                            "(the data of the fit are not available, or an argument cannot be evaluated); give the data of the fit, or use csc() or directcif()")


def window_risk(fit, d, times, cause, s, K, others=None, risk=predicted_risk):
    """The risk in the window after s of a subject event-free at s, from a model of the whole follow-up: (F(s + t) - F(s)) / (1 - F(s)); with competing events
    (F_c(s + t) - F_c(s)) / (1 - sum_k F_k(s)). Subjects at risk at s: van Houwelingen (2007), sec. 2. others: the fg() fits of every cause, whose incidences
    are made coherent (an extension). risk: how the model gives its risk at given times."""
    refuse(fit, cause)
    if isinstance(fit, (BinRegFit, PseudoGLMFit)):
        raise InvalidInputError("landmark: cifreg_binom() and pseudo_glm() model the risk at chosen times from time 0 and give no risk after a later time")
    at = np.r_[s, _ew.ew(_ew.ADD, times, s)]
    if K == 1:
        F = risk(fit, d, at, 1)
        gone = F[:, 0]
    else:
        if others is not None:
            own_cause(fit.cause, cause)
            grid = np.unique(at)
            e = cif_coherent(*others, newdata=d, times=grid, interval=False).estimates
            place = np.searchsorted(grid, at)
            every = [e["coherent"][e["cause"] == k].reshape(-1, len(grid))[:, place] for k in range(1, K + 1)]
        elif isinstance(fit, (CSCFit, ParCSCFit, SurvXForest)) or isinstance(fit, DirectCIFFit) and fit.estimation != "weighted":
            every = [predicted_risk(fit, d, at, k) for k in range(1, K + 1)]
        else:
            raise InvalidInputError(f"landmark: with competing events the risk after {text(s)} of a subject still event-free needs the incidences of every cause; use csc(), directcif() (joint or "
                                    "constrained) or a competing-risks rforest()")
        F, gone = every[cause - 1], every[0][:, 0]
        for other in every[1:]:
            gone = _ew.ew(_ew.ADD, gone, other[:, 0])
    left = np.asarray(_ew.ew(_ew.COMPLEMENT, gone))
    none = int(np.count_nonzero(left <= 1e-12))
    if none:
        raise InvalidInputError(f"landmark: for {none} subject(s) still event-free at {text(s)} the model gives no probability of being event-free at that time, so their later risk is not "
                                "defined; the model does not fit these subjects (try another model or an earlier time)")
    nt = len(times)
    r = _ew.ew(_ew.DIV, _ew.ew(_ew.SUB, F[:, 1:].reshape(-1), np.repeat(F[:, 0], nt)), np.repeat(left, nt))
    return np.asarray(_ew.ew(_ew.PMIN, _ew.ew(_ew.PMAX, r, 0), 1)).reshape(-1, nt)


# ---------------------------------------------------------------------------------------------- the score of the concordance index
def score_of(x, given, d, cause, n):
    """A score that does not depend on time, and how it was found: the one supplied or registered, or the linear predictor of a Cox, Fine-Gray or cause-specific
    Cox model. (None, None) when there is none."""
    def fine(v, how):
        v = numeric_vector(v, f"the score ({how})")
        if len(v) != n:
            raise InvalidInputError(f"the score ({how}) has {len(v)} values but there are {n} subjects")
        if not np.isfinite(v).all():
            raise InvalidInputError(f"the score ({how}) has missing or non-finite values")
        return np.ascontiguousarray(v), how
    if given is not None:
        return fine(call_named(given, x, newdata=d, cause=cause) if callable(given) else given, "the score supplied in score =")
    if isinstance(x, SurvXRisk) or d is None:
        return None, None
    entry = _registered(x)
    if entry is not None and entry["score"] is not None:
        try:
            v = call_named(entry["score"], x, newdata=d, cause=cause)
        except Exception as e:
            raise InvalidInputError(f"the score registered with assess_register() for class '{type(x).__name__}' failed: {e}") from e
        return fine(v, "the score registered with assess_register()")
    how, lp = "the linear predictor of the model", None
    try:
        if isinstance(x, CSCFit):
            if not is_supermodel(x) and cause <= x.K:
                rows = x._rows_of(d)
                lp = _core.linpred(rows.X, x._betas()[cause - 1], rows.total(cause))
                how = (f"the linear predictor of the cause-specific hazard model of cause {cause} (it ranks the cause-specific hazard, which need not order the cumulative incidences)")
        elif isinstance(x, CoxFit):
            lp = x.predict(d, type="lp") if x.tt is None else None
        elif isinstance(x, FineGrayFit):
            lp = _core.linpred(sx_new_x(x._frame, d)[0], x.coefficients.values, sx_new_offset(x._frame, d))
        elif not isinstance(x, MODELS) and callable(getattr(x, "predict_log_partial_hazard", None)):                                # lifelines
            lp = x.predict_log_partial_hazard(_frame(d))
        elif not isinstance(x, MODELS) and hasattr(x, "coef_") and hasattr(x, "feature_names_in_") and callable(getattr(x, "predict_survival_function", None)):   # scikit-survival
            lp = x.predict(_frame(d)[list(x.feature_names_in_)])
        lp = None if lp is None else np.asarray(lp, dtype=np.float64).reshape(-1)
    except Exception:                                          # no score can be made: the risk at the first time takes its place, with a note
        lp = None
    return (None, None) if lp is None or len(lp) != n or not np.isfinite(lp).all() else (np.ascontiguousarray(lp), how)
