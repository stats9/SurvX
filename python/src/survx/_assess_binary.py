"""assess(outcome=...): predicted probabilities of a binary outcome, without times and without censoring (r/R/zzc-assess-binary.R).

The estimators are those of an uncensored outcome at one time: a case is an event at time 1 and a control a subject seen without the event until time 2, so that every
weight is 1. The variance of the AUC (DeLong et al. 1988) and the logistic models of the calibration (sc_binary_calibration) are those of a binary outcome."""
import numpy as np

from . import _core, _ew, _evaluate, _refit, _render, _roc
from ._errors import InvalidInputError, InvalidTypeError, check, warn
from ._evaluate import text
from ._lib import lib
from ._result import Generics
from ._risk import BELOW_HALF
from ._rng import resolve_seed
from ._rvalues import column_names
from ._settings import Record
from ._sources import _frame, _limits, _refuse, by_source, call_named, cases, checked, column, n_rows
from ._validate import _is_pandas_categorical
from .methods import upper_quantile
from .metrics import _design, bootstrap_band
from .performance import DecisionCurve, decision_curve
from .results import Curves, Table
from .risk_input import SurvXRisk, _registered

MEASURES = ("brier", "auc", "calibration", "slope", "decision", "roc", "threshold")
MEANINGLESS = {"ibs": "the integrated Brier score averages over several times", "d": "D and R2_D are defined for a time to an event",
               "cindex": 'the concordance index of a binary outcome is its AUC: use measures = "auc"'}
ONCE, SMOOTHLESS = np.array([1.0]), 8                     # the time of every case; the bit of the mask that leaves the smooth curve out
SLOPE = ("slope", "se", "lower", "upper", "in_the_large", "in_the_large_se", "in_the_large_lower", "in_the_large_upper")


def names_of(outcome, data):
    """The name of the outcome, and how its control and its case are written."""
    v, name = column(outcome, data, "outcome"), outcome if isinstance(outcome, str) else "outcome"
    if _is_pandas_categorical(v):
        control, case = (str(k) for k in (v.cat.categories if hasattr(v, "cat") else v.categories))
    else:
        control, case = ("False", "True") if np.asarray(v).dtype.kind == "b" else ("0", "1")
    return {"name": name, "case": case, "control": control}


def logistic(y, risk, zq=0.0, weights=None, cluster=None, grid=None):
    """The logistic calibration of one source: (whether there is a smooth curve, its value at every subject, on the grid, ICI E50 E90, slope and calibration in the large)."""
    n, ng = len(y), 0 if grid is None else len(grid)
    observed, out, at = np.empty(n), np.empty(11), np.empty(max(ng, 1))
    rc = lib.sc_binary_calibration(n, y, np.ascontiguousarray(risk), zq, weights, cluster, observed, out, ng, grid, at)
    if rc < 0:
        check(rc, "calibration")
    return rc == 0, observed, at[:ng], out[:3], out[3:]


def measures(y, risks, groups, level, mask=7, weights=None, cluster=None, fits=None):
    """_evaluate.measures() with the smooth calibration curve of the logistic model. fits: the logistic calibration of every source when it is already there."""
    smooth = mask & 4 and not mask & SMOOTHLESS
    A, ref = _evaluate.measures(np.where(y == 1, 1.0, 2.0), y, risks, ONCE, 1, groups, level, None, mask | SMOOTHLESS if smooth else mask, weights, cluster)
    if smooth:
        for k, r in enumerate(risks):
            if not np.isnan(r).any():
                A[k, 0, [_evaluate.COL[c] for c in ("ici", "e50", "e90")]] = (logistic(y, r[:, 0], 0.0, weights, cluster) if fits is None else fits[k])[3]
    return A, ref


def areas(y, risks, labels, weights, cluster, level):
    """The areas and every paired difference (DeLong et al. 1988)."""
    e = _roc.binary(y, np.column_stack([r[:, 0] for r in risks]), weights, cluster)
    return _roc.area_tables(e.auc, e.cov, labels, np.array([np.nan]), level)


def area_pair(compare, labels, m, r):
    """Difference, se and p-value of source m minus source r."""
    i, = np.flatnonzero((compare["source1"] == labels[min(m, r)]) & (compare["source2"] == labels[max(m, r)]))
    d = compare["diff"][i]
    return d if m < r else _ew.ew(_ew.NEG, d), compare["se"][i], compare["p"][i]


def pair_differences(labels, y, risks, chosen, weights, cluster, level):
    """As _evaluate.pair_differences(): the reference of a pair is the source with the lower Brier score."""
    use, rows, M = [k for k in ("brier", "auc") if k in chosen], [], len(risks)
    if M < 2 or not use:
        return None
    compare = areas(y, risks, labels, weights, cluster, level)[1] if "auc" in use else None
    for a in range(M):
        for b in range(a + 1, M):
            A, ref = measures(y, [risks[a], risks[b]], 2, level, 1, weights, cluster)
            if ref[0] < 0:
                continue
            m, r = ((b, a), (a, b))[int(ref[0])]
            for k in use:
                v = A[1 - ref[0], 0, [_evaluate.COL[c] for c in ("brier_diff", "brier_diff_se", "brier_diff_p")]] if k == "brier" else area_pair(compare, labels, m, r)
                rows.append((k, labels[m], labels[r], *v))
    if not rows:
        return None
    rows.sort(key=lambda r: use.index(r[0]))
    out = _roc.rows(("measure", "model", "reference", "difference", "se", "p"), rows)
    holm = np.empty(len(rows))
    for k in use:
        i = np.flatnonzero(out["measure"] == k)
        adjusted = np.empty(len(i))
        check(lib.sc_p_adjust_holm(len(i), out["p"][i], adjusted), "p-value adjustment")
        holm[i] = adjusted
    return Table({**out, "p_holm": holm})


def calibration(y, risk, groups, level, weights, cluster, B, seed, fit):
    """The table of calibration() for a binary outcome: the risk groups of the core with the smooth curve of the logistic model."""
    n, time, r = len(y), np.where(y == 1, 1.0, 2.0), np.ascontiguousarray(risk)
    pred, obs, size, err, m = np.zeros(groups), np.zeros(groups), np.zeros(groups), np.zeros(1), np.zeros(1, dtype=np.int32)
    check(lib.sc_calibration(n, time, y, 1, r, 1.0, groups, pred, obs, size, err, m, weights), "calibration")
    k, a = int(m[0]), measures(y, [r.reshape(-1, 1)], groups, level, 4 | SMOOTHLESS, weights, cluster)[0][0, 0]
    fitted, observed, _, ici, _ = fit
    o, band = np.argsort(r, kind="stable"), None
    if B and fitted:
        def curve(rows, grid):
            ok, _, at, _, _ = logistic(y[rows], r[rows], 0.0, None if weights is None else weights[rows], None, grid)
            return ok, at
        band = bootstrap_band(curve, r, cluster, B, seed, level)
    return Table({"group": np.arange(1, k + 1), "n": size[:k], "predicted": pred[:k], "observed": obs[:k]},
                 attrs={"error": float(err[0]), "oe": a[[_evaluate.COL[c] for c in ("oe", "oe_lower", "oe_upper")]], "ici": ici[0], "e50": ici[1], "e90": ici[2],
                        "smooth": Table({"predicted": r[o], "observed": observed[o]}) if fitted else None, "band": band})


# ---------------------------------------------------------------------------------------------- the sources
def _vector(v):
    """A one-dimensional array of numbers, or None."""
    if v is None or isinstance(v, (str, bytes, dict, Generics)) or np.isscalar(v) or _is_pandas_categorical(v) or not (hasattr(v, "__len__") and hasattr(v, "__getitem__")):
        return None
    try:
        a = np.asarray(v)
    except (TypeError, ValueError):
        return None
    if a.dtype.kind == "O":
        try:
            a = a.astype(np.float64)
        except (TypeError, ValueError):
            return None
    if a.ndim == 2 and a.shape[1] == 1:
        a = a[:, 0]
    return a.astype(np.float64) if a.dtype.kind in "iuf" and a.ndim == 1 else None


def sources(x):
    """The sources by name: vectors of probabilities, risk_input() objects of one time and fitted models."""
    if hasattr(x, "columns") and hasattr(x, "keys"):                              # a data frame: one source in each column
        x = {str(k): x[k] for k in column_names(x)}
    elif isinstance(x, np.ndarray) and x.ndim == 2:
        x = list(x.T)
    named = isinstance(x, dict) and not isinstance(x, Generics)
    single = not named and (not isinstance(x, (list, tuple)) or len(x) and all(isinstance(v, (int, float, np.number)) and not isinstance(v, bool) for v in x))
    names, items = ([str(k) for k in x], list(x.values())) if named else ([""], [x]) if single else ([""] * len(x), list(x))
    if not items:
        raise InvalidTypeError("x must hold predicted probabilities, a risk_input() object or a fitted model, or a dict or list of them")
    for i, v in enumerate(items):
        numbers = _vector(v)
        if numbers is not None:
            items[i] = numbers
        elif isinstance(v, SurvXRisk):
            if len(v.times) != 1:
                raise InvalidInputError(f"element {i + 1} of x holds the risks at {len(v.times)} times, but a binary outcome has no time: give the probabilities of one of them, or time and "
                                        "status in place of outcome")
        elif v is None or isinstance(v, (bool, int, float, np.number, np.bool_, str, bytes, list, tuple, set, np.ndarray)) or isinstance(v, dict) and not isinstance(v, Generics) \
                or hasattr(v, "to_numpy") or _is_pandas_categorical(v):
            raise InvalidTypeError(f"element {i + 1} of x is neither a vector of predicted probabilities, a risk_input() object nor a fitted model (it is of class '{type(v).__name__}')")
        else:
            _refuse(v, i + 1, None)
    many = len(items) > 1
    for i, v in enumerate(items):
        if not names[i]:
            plain = isinstance(v, (np.ndarray, SurvXRisk))
            names[i] = v.label if isinstance(v, SurvXRisk) and v.label != "risk" else ("risk" if plain else getattr(v, "_r_class", None) or type(v).__name__) + (f" {i + 1}" if many else "")
    if len(set(names)) < len(names):
        raise InvalidInputError("the sources need different names (give a dict)")
    return dict(zip(names, items))


def _of_model(x, d, says):
    """The probability of the case from a model that is not of this package: predict_proba() of a classifier, by the column of the case; predict() of a logistic or probit
    model of statsmodels."""
    entry = _registered(x)
    if entry is not None:
        return call_named(entry["predict"], x, newdata=d, times=None, cause=1)
    if callable(getattr(x, "predict_survival_function", None)):
        raise InvalidTypeError("it predicts the time to an event, but a binary outcome has no time; give time and status in place of outcome")
    f, model = getattr(x, "predict_proba", None), getattr(x, "model", None)
    if callable(f):
        frame, columns = _frame(d), getattr(x, "feature_names_in_", None)
        if columns is None:
            raise InvalidInputError("the model does not hold the names of its columns (fit it on a data frame), so that they cannot be found in the data")
        p, classes = np.asarray(f(frame[list(columns)])), [str(k) for k in getattr(x, "classes_", ("0", "1"))]
        if p.ndim != 2 or p.shape[1] != 2:
            raise InvalidInputError(f"it gives the probabilities of {p.shape[1] if p.ndim == 2 else 1} classes, not of two")
        return p[:, classes.index(says["case"]) if says["case"] in classes else 1]
    kind = type(model).__name__
    if model is not None and hasattr(x, "params") and callable(getattr(x, "predict", None)):
        family = type(getattr(model, "family", None)).__name__
        if kind not in ("Logit", "Probit") and family != "Binomial":
            raise InvalidTypeError(f"it is a model of the kind {kind}{f' with the family {family}' if kind in ('GLM', 'GEE') else ''}, not a logistic, probit or binomial model")
        frame = _frame(d)
        return np.asarray(x.predict(frame if getattr(model, "formula", None) is not None else frame[list(model.exog_names)]))
    raise InvalidTypeError("it has no method predict_proba()")


def risk_of(x, d, n, name, own, says):
    """The predicted probability of the case, a matrix with one column."""
    if isinstance(x, (np.ndarray, SurvXRisk)):
        r = x if isinstance(x, np.ndarray) else x.risk[:, 0]
        if len(r) != n:
            raise InvalidInputError(f"{name}: {len(r)} predicted probabilities but {n} subjects in the outcome")
    elif d is None:
        raise InvalidInputError(f"{name}: give data to predict for (data = )")
    elif own is not None:
        try:
            r = call_named(own, x, newdata=d, times=None, cause=1)
        except Exception as e:
            raise InvalidInputError(f"{name}: the function given in predict = failed: {e}") from e
    elif isinstance(x, Generics):
        raise InvalidInputError(f"{name}: a model of class '{x._r_class}' predicts the risk of an event by a time, but a binary outcome has no time: give time and status in place of outcome, or "
                                "predict = function(object, newdata) with the probability of the case")
    else:
        try:
            r = _of_model(x, d, says)
        except Exception as e:
            raise (InvalidTypeError if isinstance(e, InvalidTypeError) else InvalidInputError)(
                f"{name}: assess() could not get predicted probabilities from a model of class '{type(x).__name__}': {str(e).rstrip('.')}. Give the probabilities themselves (a vector), or "
                "predict = function(object, newdata) that returns them") from e
    v = _vector(r)
    if v is not None and len(v) == n and np.isfinite(v).all():
        low, high = _limits(v)
        if low < 0 or high > 1:
            raise InvalidInputError(f"{name}: the predictions are not probabilities (range {text(low)} to {text(high)}); give the probability of the case")
    return np.ascontiguousarray(checked(r, n, ONCE, name))


# ---------------------------------------------------------------------------------------------- the notes
def _design_notes(weights, cluster, clusters):
    out = []
    if weights is not None:
        total, squares = _core.reduce(_core.SUM, weights), _core.reduce(_core.SUM, np.asarray(_ew.ew(_ew.MUL, weights, weights)))
        out.append("case weights: every measure is the one of the data set in which subject i is repeated weight i times (exact for whole-number weights); the standard errors treat the weights as "
                   "part of each subject's data (an extension of the cited estimators); the effective sample size is "
                   f"{text(_ew.ew(_ew.ROUND_DIGITS, _ew.ew(_ew.DIV, _ew.ew(_ew.MUL, total, total), squares), 1))} of {len(weights)} subjects")
    return out + clusters(None, cluster)


def no_time(given):
    """The arguments that belong to a time to an event: refused when they are given and differ from their defaults."""
    if given:
        many = len(given) > 1
        raise InvalidInputError(f"assess(): with outcome = (a binary outcome) there is no time and no censoring, so {', '.join(given)} {'have' if many else 'has'} no meaning; leave "
                                f"{'them' if many else 'it'} out, or give time and status in place of outcome")


def evaluate(x, outcome, data, asked, groups, level, thresholds, predict, fit, validation, folds, B, rng, cluster, weights, bands, by, cutoffs, q, tools):
    """The attributes of the RiskAssessment. tools: functions of assess.py (the choice of the reference, the table, the note on clusters)."""
    if asked is None:
        chosen = [k for k in MEASURES if k != "threshold"]
    else:
        for k in asked:
            if k in MEANINGLESS:
                raise InvalidInputError(f'measures = "{k}" has no meaning for a binary outcome: {MEANINGLESS[k]}')
        chosen = asked
    named = sources(x)
    labels, M = list(named), len(named)
    own = by_source(predict, labels, "predict", callable)
    fits, validated = by_source(fit, labels, "fit", callable) if fit is not None else None, validation != "none"
    if not validated and fits is not None:
        raise InvalidInputError('fit = is used only with validation = "cv" or "bootstrap"')
    if validated and fits is None:
        raise InvalidInputError(f'validation = "{validation}" needs fit = function(data), which fits the model to a training set and returns a model (or a dict of such functions with the names '
                                "of the sources)")
    if validated and data is None:
        raise InvalidInputError("validation by refitting needs data (data = ): the training sets are rows of it")
    refitted = [k for k in chosen if k in ("brier", "auc", "calibration", "slope", "threshold")]
    if validated and not refitted:
        raise InvalidInputError(f'validation = "{validation}" refits for the Brier score (with IPA), the AUC, calibration (O/E, ICI), the calibration slope and the values at cutoffs; measures = '
                                f"{', '.join(f'{chr(34)}{k}{chr(34)}' for k in chosen)} asks none of them: add one, or leave validation out")
    by = tools["by"](by, chosen)
    y = cases(outcome, data)
    says, n = names_of(outcome, data), len(y)
    if not n:
        raise InvalidInputError("the outcome needs at least one case and one control")
    if data is not None and n_rows(data) != n:
        raise InvalidInputError(f"outcome has {n} values but data has {n_rows(data)} rows")
    w, cl = _design(weights, cluster, n, "assess", data)
    used = np.ones(n, dtype=bool) if w is None else w > 0
    size, events = int(np.count_nonzero(used)), int(np.count_nonzero(used & (y == 1)))
    if not events or events == size:
        raise InvalidInputError("the outcome needs at least one case and one control")
    risks, notes = {k: risk_of(v, data, n, k, own[k], says) for k, v in named.items()}, []
    each, curved = list(risks.values()), {"calibration", "slope"} & set(chosen)
    for k, r in risks.items():
        if (r == r[0]).all():
            notes.append(f"{k}: every subject has the same predicted probability, so the model does not discriminate (AUC 0.5) and has no smooth calibration curve and no slope")
        edge = int(np.count_nonzero((r == 0) | (r == 1)))
        if edge and curved:
            notes.append(f"{k}: {edge} predicted {'probabilities are' if edge > 1 else 'probability is'} exactly 0 or 1, whose logit is infinite; the smooth calibration curve and the slope take "
                         "1e-10 and 1 - 1e-10, and the slope depends strongly on such values")
    few = min(events, size - events)
    if few < 5:
        notes.append(f"only {few} subject{'s' if few != 1 else ''} in the smaller of the two groups: the estimates are unstable")
    g = min(groups, max(size // 20, 2))
    if g < groups and "calibration" in chosen:
        notes.append(f"groups reduced from {groups} to {g} (at least 20 subjects per calibration group)")
    notes += _design_notes(w, cl, tools["notes"])
    said = [*(["standard error of the Brier score: that of a mean of squared differences"] if "brier" in chosen else []),
            *(["standard errors and tests of the AUC: DeLong et al. (1988)"] if "auc" in chosen else [])]
    if said:
        notes.append("; ".join(said))

    time, A, ref = np.where(y == 1, 1.0, 2.0), None, None
    # the lowest Brier score names the reference, also when only the AUC is asked for
    mask = ("brier" in chosen or M > 1 and "auc" in chosen) + 2 * ("auc" in chosen) + 4 * ("calibration" in chosen)
    smooth = [logistic(y, r[:, 0], upper_quantile(level), w, cl) for r in each] if curved else None
    if mask:
        A, ref = measures(y, each, g, level, mask, w, cl, smooth)
    table, compare = tools["table"](labels, ONCE, A, ref, chosen), None
    if "auc" in chosen:
        auc, compare = areas(y, each, labels, w, cl, level)
        table.update(auc=auc["auc"], auc_se=auc["se"], auc_lower=auc["lower"], auc_upper=auc["upper"])
        for k, v, top in zip(labels, auc["auc"], auc["upper"]):
            if top < BELOW_HALF:
                told = (f"{k}: the AUC is {v:.3f}, with its whole interval below 0.5: the cases have LOWER predicted probabilities than the others. Check that the predictions are the probability "
                        f"of the case (outcome = {says['case']}) and not of the other value")
                notes.append(told)
                warn(f"assess(): {told}")
    if M > 1 and A is not None and by is not None:
        r = int(_evaluate.best("auc", table["auc"], M, 1)[0]) if by == "auc" else int(ref[0])
        if by == "auc" and "brier" in chosen:
            _evaluate.rebase(table, np.array([r]), time, y, ONCE, 1, each, None, w, cl, None)
        if "auc" in chosen and r >= 0:
            for m in range(M):
                table["auc_diff"][m], table["auc_diff_se"][m], table["auc_diff_p"][m] = (0.0, np.nan, np.nan) if m == r else area_pair(compare, labels, m, r)
        table["reference"] = np.array([None if r < 0 else labels[r]] * M, dtype=object)

    random = validated or q is not None or bands > 0 and "calibration" in chosen
    seed, zq = resolve_seed(rng) if random else None, upper_quantile(level)
    cal = dec = roc = slope = threshold = val = None
    if "calibration" in chosen:
        if bands:
            notes.append(f"calibration band: pointwise {_render.pct(level)} percentile bootstrap interval of the smooth calibration curve ({bands} replicates, resampling "
                         f"{'subjects' if cl is None else 'whole clusters'}; Efron and Tibshirani 1993)")
        cal = {k: [calibration(y, r[:, 0], g, level, w, cl, bands, seed, f)] for (k, r), f in zip(risks.items(), smooth)}
        if np.isnan(table["ici"]).any():
            notes.append("smooth calibration curve (ICI, E50, E90): missing where the 10th, 50th and 90th percentiles of the predictions are not distinct or fewer than 3 cases or controls are there")
        notes.append("smooth calibration curve: a logistic model of the outcome with a restricted cubic spline (3 knots) of the logit of the predicted probability (Austin et al. 2020, sec. 2)")
    if "slope" in chosen:
        v = np.array([f[4] for f in smooth])
        slope = Table({"source": np.array(labels, dtype=object), **dict(zip(SLOPE, v.T.copy()))})
        if np.isnan(v[:, 0]).any():
            notes.append("calibration slope: missing where the predictions are constant or separate the cases from the controls completely (the estimate is infinite)")
        notes.append("calibration slope: the coefficient of the logit of the predicted probability in a logistic model of the outcome; calibration in the large: the intercept when that slope is "
                     "fixed at 1 (Steyerberg et al. 2004)")
        table.update(slope=slope["slope"], slope_se=slope["se"], slope_lower=slope["lower"], slope_upper=slope["upper"])
    if "decision" in chosen:
        dec = DecisionCurve(table=decision_curve({k: r[:, 0] for k, r in risks.items()}, time, y, t=1.0, thresholds=thresholds, weights=w).table, t=np.nan, cause=1, n=n)
    if "roc" in chosen:
        curves = {k: _evaluate.roc(time, y, r[:, 0], 1.0, 1, None, w) for k, r in risks.items()}
        roc = Curves({k: Table(dict(zip(("threshold", "sensitivity", "specificity"), v))) for k, v in curves.items()}, {"time": np.nan})
    if validated:
        val = _refit.validate(fits, named, risks, own, dict.fromkeys(labels), data, time, y, ONCE, 1, validation, folds, B, seed, g, level, w, cl, refitted,
                              {"cutoffs": q, "zq": zq, "level": level,
                               "binary": {"risk": lambda m, d, size, k: risk_of(m, d, size, k, own[k], says), "measures": measures, "slope": lambda *a: logistic(a[0], a[1], 0.0, *a[2:])[4][0]}})
        notes += val.pop("notes")
        val["table"], val["threshold"] = timeless(val["table"]), timeless(val["threshold"])
    if q is not None:
        threshold = timeless(_evaluate.thresholds(each, labels, ONCE, time, y, 1, q, None, w, cl, level, B, seed)[0])
        notes.append("sensitivity, specificity, PPV and NPV at the cutoffs: proportions, a subject being positive when the predicted probability is at least the cutoff; the predictive values hold "
                     f"for the prevalence of the sample; intervals: {_render.pct(level)} percentile bootstrap ({B} replicates, resampling {'subjects' if cl is None else 'whole clusters'}; Efron and "
                     "Tibshirani 1993)")
    record = Record("assess", {"outcome": outcome, "measures": chosen, "groups": g, "level": level, "validation": validation, "folds": folds, "B": B, "rng": None, "cluster": cluster,
                               "weights": weights, "calibration_band": bands, "by": by, "cutoffs": q}, seed=seed,
                    seed_from=None if seed is None else "generator" if isinstance(rng, np.random.Generator) else "user")
    return dict(
        settings=record, _record=record, outcome=says, table=timeless(Table(table)), calibration=cal, decision=dec, concordance=None, measures=chosen,
        skipped=Table({"measure": np.array([], dtype=object),
                                                                                                                                      "reason": np.array([], dtype=object)}),
        notes=list(dict.fromkeys(notes)), labels=labels, times=np.array([np.nan]), cause=1, n=n, events=np.array([float(events)]), level=level, groups=g, censoring=None, landmark=None,
        integrated=None, by=by, pairs_data={"status": y, "weights": w, "cluster": cl} if M > 1 else None, cindex_info=None, roc=roc, slope=slope, threshold=threshold, dstat=None, risks=risks,
        validation=val)


def timeless(t):
    """A table without its column of times."""
    return None if t is None else Table({k: t[k] for k in t.names if k != "time"}, attrs=t.attrs)
