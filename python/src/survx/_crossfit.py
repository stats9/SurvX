"""What compare_models() and model_scan() share: the checks of the data, the folds, the fits to the full data and to the training sets, and the tables of
the measures, apparent and cross-validated (r/R/compare.R). Orchestration only: the folds and every measure come from the core."""
import inspect
import warnings
from collections import namedtuple

import numpy as np

from . import _core, _ew, _evaluate
from ._errors import InvalidInputError, InvalidTypeError, SurvXError, check, warn
from ._evaluate import shown, text
from ._formula import _all_vars, sx_frame, written_out
from ._lib import lib
from ._models import SurvXFit, _not_nested, codes_of
from ._result import Generics
from ._reval import Env
from ._risk import MODELS, fixed_time, predicted_risk
from ._rlang import deparse, parse_formula
from ._rvalues import as_factor, row_na
from ._sources import all_causes, checked, foreign_risk, is_supermodel, n_rows, rows_of, window_risk
from ._validate import numeric_vector, whole
from .csc import CSCFit, ParCSCFit
from .cure import CureFit
from .directcif import DirectCIFFit
from .fg_path import SurvXFGPath
from .finegray import FineGrayFit
from .frailty import FrailtyFit
from .metrics import ASSESS_COLS
from .parametric import ParSurvFit
from .results import Table

MEASURES = ("brier", "ibs", "auc", "calibration", "d", "threshold")
PARTS = {"ipa": "brier", **dict.fromkeys(("oe", "ici", "e50", "e90", "calib_error"), "calibration")}
FIRST = ("brier", "ipa", "auc", "calib_error")                       # the first columns of the table; the others follow in this order
OTHERS = ("brier_se", "brier_lower", "brier_upper", "auc_se", "auc_lower", "auc_upper", "oe", "oe_lower", "oe_upper", "ici", "e50", "e90", *_evaluate.DIFFS)
BLOCK = {"brier": ("brier", "ipa"), "auc": ("auc",), "calibration": ("calib_error", "oe", "ici", "e50", "e90")}
D_COLS = {"d": 0, "d_lower": 2, "d_upper": 3, "r2_d": 4, "r2_d_lower": 5, "r2_d_upper": 6}
ONLY_ONE = "D and R2_D are defined for one type of event"
Fitted = namedtuple("Fitted", "fitted why fit app pooled failed not_converged")
Candidate = namedtuple("Candidate", "name fit risk")


# ---------------------------------------------------------------------------------------------- the arguments
def check_measures(v, fn):
    """measures = as a list of names; None: "auto"."""
    if isinstance(v, str) and v == "auto":
        return None
    said = f'{fn}: measures: "auto" or any of ' + ", ".join(f'"{k}"' for k in MEASURES)
    v = [v] if isinstance(v, str) else v
    if not isinstance(v, (list, tuple, np.ndarray)) or not len(v) or not all(isinstance(k, str) for k in v):
        raise InvalidTypeError(said)
    for k in v:
        if k not in MEASURES:
            low = k.lower()
            hint = ('"auto" is used alone: to add a measure, list every one that is wanted' if k == "auto" else f'names are in lower case: "{low}"' if low in MEASURES else
                    f'it is reported with measures = "{PARTS[low]}"' if low in PARTS else
                    'the concordance index is not a proper measure for risks at a time horizon (Blanche et al. 2019); assess(measures = "cindex") or cindex() give it for one model'
                    if low == "cindex" else "it is a figure or a number of one model: use assess() on the fitted model" if low in ("slope", "decision", "roc") else None)
            raise InvalidInputError(f'{fn}: "{k}" is not a measure here{"; " + hint if hint else ""}. {said[len(fn) + 2:]}')
    return list(dict.fromkeys(str(k) for k in v))


def check_cutoffs(cutoffs, asked, fn):
    if cutoffs is None:
        if asked:
            raise InvalidInputError(f'{fn}: measures = "threshold" needs cutoffs =, the predicted-risk values at which to read sensitivity, specificity, PPV and NPV (for example '
                                    "cutoffs = [0.1, 0.2])")
        return None
    if not asked:
        raise InvalidInputError(f'{fn}: cutoffs = is used only with measures = "threshold"')
    q = numeric_vector(np.atleast_1d(cutoffs) if np.isscalar(cutoffs) and not isinstance(cutoffs, (str, bool)) else cutoffs, "cutoffs")
    if not len(q) or not ((q >= 0) & (q <= 1)).all():
        raise InvalidInputError(f"{fn}: cutoffs must be numbers between 0 and 1")
    return np.unique(q)


def check_times(times, what):
    t = numeric_vector(np.atleast_1d(times) if np.isscalar(times) and not isinstance(times, (str, bool)) else times, "times")
    if not len(t) or not np.isfinite(t).all() or (t <= 0).any():
        raise InvalidInputError(what)
    return np.unique(t)


def check_cause(cause):
    return whole(cause, "cause", 1)


def model_list(models, single):
    """models = as a dict by name: objects of sx_model(), which name themselves, and functions by the names of a dict. single: the class of sx_model()."""
    if isinstance(models, single):
        models = [models]
    if isinstance(models, dict):
        names, items = [str(k) for k in models], list(models.values())
    elif isinstance(models, (list, tuple)):
        names, items = [""] * len(models), list(models)
    else:
        names, items = [], []
    if not items or not all(callable(m) for m in items):
        raise InvalidTypeError("models must be a list of sx_model() objects, or a dict by name of sx_model() objects and functions function(formula, data)")
    for k, m in zip(names, items):
        if not isinstance(m, single) and not _two_arguments(m):
            raise InvalidTypeError(f"models: the function '{k}' must have two arguments, function(formula, data): the formula of the comparison and the rows of a training set")
    names = [k or getattr(m, "name", "") if isinstance(m, single) else k for k, m in zip(names, items)]
    if not all(names):
        raise InvalidInputError('models: give a name to every function: a dict such as {"my model": lambda formula, data: ...}')
    unique_names(names)
    return dict(zip(names, items))


def unique_names(names):
    seen = set()
    for k in names:
        if k in seen:
            raise InvalidInputError(f"models: two models are named '{k}'; give them different names (a dict by name)")
        seen.add(k)


# ---------------------------------------------------------------------------------------------- the data
def complete_data(formula, data):
    """The formula with its dot written out, so that every model gets the same covariates in every training set, and the rows without a missing value in its
    variables."""
    node, env = parse_formula(formula), Env(data, train=False)
    names = list(env.names)
    node = written_out(node, names)
    bad = np.zeros(n_rows(data), dtype=bool)
    for v in _all_vars(node):
        if v in names:
            bad |= np.asarray(row_na(env.get(v)), dtype=bool)
    return deparse(node), rows_of(data, np.flatnonzero(~bad)) if bad.any() else data


def frame_of(formula, data, fn, **allowed):
    f = sx_frame(formula, data, what=fn, frailty_ok=True, offset_ok=True, specials_ok=True, **allowed)
    n = n_rows(data)
    if len(f.time) != n:
        raise InvalidInputError(f"a term of the formula has no value in {n - len(f.time)} row(s) where data has no missing value, for example the logarithm of a negative number: every model "
                                "needs the same subjects, so remove these rows or make the variable a column of data")
    return f


def groups_of(f):
    """The clusters of the subjects by cluster() or frailty(), as codes; None: independent subjects."""
    v = f.frailty if f.frailty is not None else f.cluster
    return None if v is None else np.ascontiguousarray(as_factor(v).codes, dtype=np.int32)


def tell_late(times, time, fn, landmark=None):
    """Times beyond the last observed time are computed and flagged, as in assess(): no censoring weight can be estimated there (Gerds and Schumacher 2006)."""
    last = _core.reduce(_core.MAX, time)
    out = times[times > last]
    if len(out):
        warn(f"{fn}: UNRELIABLE VALUES at time {shown(out)}: beyond the last observed time ({text(last)}{'' if landmark is None else ', counted from the landmark'}). No subject is under "
             f"observation there, so the measures cannot be interpreted; give times up to {text(last)}")


# ---------------------------------------------------------------------------------------------- folds and fits
def folds_of(status, cluster, folds, seed):
    """The fold (1, 2, ...) of every subject: stratified by the event status (Hornung 2020), or whole clusters when the data are clustered."""
    if cluster is None:
        units, strata = len(status), codes_of(status)[0]
    else:
        units = int(cluster.max()) + 1
        strata = np.zeros(units, dtype=np.int32)
    if units < folds:
        raise InvalidInputError(f"fewer {'subjects' if cluster is None else 'clusters'} ({units}) than folds ({folds})")
    out = np.zeros(units, dtype=np.int32)
    check(lib.sc_stratified_folds(units, strata, folds, seed, out), "folds")
    return out if cluster is None else out[cluster]


def model_risk(fit, d, times, cause):
    """The probability of the event by the times for the rows of the data: of a model of this package, of a class registered with assess_register(), of a model of
    lifelines or scikit-survival, or of any object with a method predict(newdata, times, cause)."""
    if isinstance(fit, Generics):
        return predicted_risk(fit, d, times, cause)
    if fit is None or isinstance(fit, (dict, list, tuple, np.ndarray, str, int, float)):
        raise InvalidTypeError(f"the function of this model did not return a fitted model but an object of class '{type(fit).__name__}'")
    return checked(foreign_risk(fit, d, times, cause), n_rows(d), times, "")


def _two_arguments(f):
    try:
        known = inspect.signature(f).parameters.values()
    except (TypeError, ValueError):
        return True
    free = [p for p in known if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD)]
    return len(free) >= 2 or any(p.kind is p.VAR_POSITIONAL for p in known)


def candidate(name, fit, times, cause, K, landmark=None):
    """A model with the risk that is scored. fit: function(formula, data). With a landmark the other causes of an fg() model are fitted too."""
    def both(formula, data):
        m = fit(formula, data)
        others = all_causes(m, K, (data,), name) if landmark is not None and K > 1 and isinstance(m, FineGrayFit) and not is_supermodel(m) else None
        return m, others

    def risk(both, d):
        if landmark is None:
            return model_risk(both[0], d, times, cause)
        return window_risk(both[0], d, times, cause, landmark, K, both[1], model_risk)
    return Candidate(name, both, risk)


def crossfit(formula, data, candidates, nt, folds, fold, quiet=False, verbose=None, fixed=None):
    """Every candidate fitted to the full data and, for two or more folds, to the other folds of every fold (K-fold cross-validation; Hastie, Tibshirani and
    Friedman 2009, sec. 7.10). app: the risks of the full-data fit; pooled: the out-of-fold risks, missing in the rows of a failed fold; failed and
    not_converged: numbers of folds. quiet: the warnings of the full-data fits are not shown. fixed: the columns that a model of chosen times fills
    (model_scan(): the requested times, without the grid of the integrated score)."""
    n = n_rows(data)

    def good(r, rows, fit):
        r = np.asarray(r, dtype=np.float64)
        need = r[:, fixed] if fixed is not None and r.ndim == 2 and fixed_time(fit) else r
        return np.ascontiguousarray(r) if r.shape == (rows, nt) and np.isfinite(need).all() else None

    def one(c):
        if verbose:
            print(f"{verbose}: {c.name}", flush=True)
        full = app = None
        why = "gives no predicted risk for every row of data at every time"
        try:
            with warnings.catch_warnings():
                if quiet:
                    warnings.simplefilter("ignore")
                full = c.fit(formula, data)
            if full[0] is None:
                why = "could not be fitted: its function returned nothing"
        except Exception as e:                                      # the reason is kept: a model that cannot use strata() or offset() says so
            why = f"could not be fitted: {e}"
        if full is not None and full[0] is not None:
            try:
                app = good(c.risk(full, data), n, full[0])
            except Exception as e:
                why = f"could not predict: {e}"
        if app is None:
            return Fitted(False, why, None, None, None, None, None)
        pooled, failed, not_converged = None, 0, 0
        if folds >= 2:
            pooled = np.full((n, nt), np.nan)
            for k in range(1, folds + 1):
                test, r = np.flatnonzero(fold == k), None
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        fk = c.fit(formula, rows_of(data, np.flatnonzero(fold != k)))
                        r = good(c.risk(fk, rows_of(data, test)), len(test), fk[0])
                except Exception:                                   # a failed fold is counted
                    pass
                if r is None:
                    failed += 1
                    continue
                not_converged += not converged(fk[0])               # the predictions are kept and the fold is counted
                pooled[test] = r
        return Fitted(True, None, full[0], app, pooled, failed, not_converged)
    return [one(c) for c in candidates]


def converged(fit):
    if isinstance(fit, (list, tuple)):
        return all(map(converged, fit))
    if isinstance(fit, (CSCFit, ParCSCFit)):
        return all(m.converged for m in fit.models.values())
    v = getattr(fit, "converged", True) if isinstance(fit, Generics) else True
    if isinstance(fit, SurvXFGPath):                                # at the chosen lambda
        v = v[fit._index(None, all_ok=False)]
    return bool(v)


def loglik(fit):
    """The log-likelihood and the number of parameters; missing where the model has none."""
    if isinstance(fit, DirectCIFFit):
        return fit.loglik, float(len(fit.coefficients))
    try:
        v = fit.logLik()
        return float(v), float(v.df)
    except Exception:
        return np.nan, np.nan


def has_full_likelihood(fit):
    return (isinstance(fit, DirectCIFFit) and fit.estimation != "weighted" or isinstance(fit, (ParCSCFit, ParSurvFit, CureFit))
            or isinstance(fit, FrailtyFit) and fit.kind == "parametric")


def aic(ll, k):
    return np.array([_core.info_criteria(a, b, 1)[0] if np.isfinite(a) else np.nan for a, b in zip(ll, k)])


def nested_tests(names, fits):
    """The likelihood-ratio tests of the pairs of full-data fits in which one model is a special case of the other; None without such a pair."""
    usable = []
    for i, f in enumerate(fits):
        if isinstance(f, SurvXFit) and not getattr(f, "robust", False):
            try:
                f._anova_ok()
                usable.append((i, f, f.logLik()))
            except SurvXError:
                continue
    rows = []
    for i, a, la in usable:
        for j, b, lb in usable:
            if i != j and lb.df > la.df and la.nobs == lb.nobs and _not_nested(a, b) is None:
                (stat,), (p,) = _core.lr_test(float(lb), float(la), lb.df - la.df)
                rows.append((names[i], names[j], stat, lb.df - la.df, p))
    return Table({k: np.array(v, dtype=object if k in ("smaller", "larger") else None) for k, v in zip(("smaller", "larger", "chisq", "df", "p"), zip(*rows))}) if rows else None


# ---------------------------------------------------------------------------------------------- the tables
def names_column(names, times):
    return np.repeat(np.array(names, dtype=object), times)


def measure_table(names, time, status, times, cause, app, cv, groups, cluster, cens, chosen):
    """One row for each model and time: every measure from the full-data fits and, ending in _cv, from the out-of-fold risks. A dict of columns."""
    M, nt = len(names), len(times)
    mask = 1 + 2 * ("auc" in chosen) + 4 * ("calibration" in chosen)       # the Brier score is always made: it names the reference of the differences

    def one(risks):
        out, ref = np.full((M, nt, len(ASSESS_COLS)), np.nan), np.full(nt, None, dtype=object)
        has = [m for m, r in enumerate(risks or []) if r is not None]
        if has:
            a, r = _evaluate.measures(time, status, [risks[m] for m in has], times, cause, groups, mask=mask, cluster=cluster, cens=cens)
            out[has] = a
            ref[:] = [None if k < 0 else names[has[k]] for k in r.tolist()]
        return out, np.tile(ref, M)
    (A, ref), (C, ref_cv) = one(app), one(cv)
    lost = [k for b, k in BLOCK.items() if b not in chosen for k in k]
    cols = {"model": names_column(names, nt), "time": np.tile(times, M)}
    for k in (*FIRST, *OTHERS):
        if k not in lost and not any(k.startswith(b + "_") for b in ("brier", "auc", "oe") if b in lost):
            j = _evaluate.COL[k]
            cols[k], cols[k + "_cv"] = A[:, :, j].reshape(-1).copy(), C[:, :, j].reshape(-1).copy()
    return {**cols, "reference": ref, "reference_cv": ref_cv}


def add_d(cols, time, status, times, app, cv):
    """D and R2_D (Royston and Sauerbrei 2004; Collett 2015, sec. 3.12.1) with the predicted risk at every time as the prognostic index."""
    for risks, end in ((app, ""), (cv, "_cv")):
        v = np.full((len(app), len(times), 7), np.nan)
        for m, r in enumerate(risks or []):
            for j in range(len(times) if r is not None else 0):
                try:
                    v[m, j] = _evaluate.dstat(time, status, r[:, j])
                except SurvXError:
                    pass
        for k, i in D_COLS.items():
            cols[k + end] = v[:, :, i].reshape(-1)


def threshold_table(names, time, status, times, cause, app, cv, cutoffs):
    """Sensitivity, specificity and predictive values at every time and cutoff, and the share of subjects called positive (predicted risk at least the cutoff):
    the cumulative/dynamic ROC curve (Heagerty et al. 2000; Blanche et al. 2013 with competing risks), without intervals."""
    M, nt, nq = len(names), len(times), len(cutoffs)
    cols = {"model": names_column(names, nt * nq), "time": np.tile(np.repeat(times, nq), M), "cutoff": np.tile(cutoffs, M * nt)}
    for risks, end in ((app, ""), (cv, "_cv")):
        v, positive = np.full((M, nt, nq, 4), np.nan), np.full((M, nt, nq), np.nan)
        for m, r in enumerate(risks or []):
            for j in range(nt if r is not None else 0):
                try:
                    v[m, j] = _evaluate.at_cutoffs(time, status, r[:, j], times[j], cause, None, None, cutoffs)
                except SurvXError:
                    pass
                positive[m, j] = [float(_ew.ew(_ew.DIV, np.count_nonzero(_ew.ew(_ew.GE, r[:, j], q)), len(time))) for q in cutoffs.tolist()]
        cols["positive" + end] = positive.reshape(-1)
        for s, k in enumerate(_evaluate.CURVE):
            cols[k + end] = v[..., s].reshape(-1)
    return cols


def integrated_table(names, time, status, times, cause, app, cv, cluster, cens):
    """The integrated Brier score of every model, apparent and cross-validated; a model without predictions is left out of the choice of the reference."""
    M = len(names)

    def one(risks):
        out, ref, has = np.full((M, 9), np.nan), None, [m for m, r in enumerate(risks or []) if r is not None]
        if has:
            out[has], r = _evaluate.integrated(time, status, [risks[m] for m in has], times, cause, cluster=cluster, cens=cens)
            ref = names[has[r]] if r >= 0 else None
        return out, np.array([ref] * M, dtype=object)
    (A, ref), (C, ref_cv) = one(app), one(cv)
    cols = {"model": np.array(names, dtype=object)}
    for k in ("ibs", "ipa", "se", "lower", "upper", "diff", "diff_p"):
        i = _evaluate.IBS_COLS.index(k)
        cols[k], cols[k + "_cv"] = A[:, i].copy(), C[:, i].copy()
    return Table({**cols, "reference": ref, "reference_cv": ref_cv})


def differences_from(by, cols, ibs, names, time, status, times, cause, app, cv, cluster, cens):
    """The differences of the table taken from the model that is best by the AUC or the integrated Brier score (the core takes them from the lowest Brier score)."""
    M, nt = len(names), len(times)
    for risks, end in ((app, ""), (cv, "_cv")):
        has = [m for m, r in enumerate(risks or []) if r is not None]
        if not has:
            continue
        at = (np.array(has)[:, None] * nt + np.arange(nt)).reshape(-1)
        values = cols["auc" + end][at] if by == "auc" else ibs["ibs" + end][has]
        part = {k: cols[k + end][at] for k in ("reference", *_evaluate.DIFFS) if k + end in cols}
        part["source"] = cols["model"][at]
        winner = _evaluate.best(by, values, len(has), nt)
        _evaluate.rebase(part, winner, time, status, times, cause, [risks[m] for m in has], None, None, cluster, cens)
        for k, v in part.items():
            if k not in ("source", "reference"):
                cols[k + end][at] = v
        for j, w in enumerate(winner.tolist()):
            if w >= 0:
                cols["reference" + end][np.arange(M) * nt + j] = names[has[w]]
