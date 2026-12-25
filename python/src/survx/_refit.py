"""Validation of the measures of assess() by refitting: K-fold cross-validation and the optimism-corrected bootstrap (r/R/zzc-assess-validate.R and
r/R/zzc-assess-validate-extra.R). Only the layout is made here; the measures come from the core."""
from itertools import accumulate

import numpy as np

from . import _core, _ew, _evaluate
from ._errors import InvalidInputError, SurvXError, check
from ._lib import lib
from ._models import codes_of
from ._sources import n_rows, risk_of, rows_of, score_of
from .performance import cindex
from .results import Table

EXTRA = ("slope", "d", "cindex", "threshold")
RANKED = ("d", "cindex")                                       # the statistics of a score
COLUMNS = {"brier": ("brier", "ipa"), "auc": ("auc",), "calibration": ("oe", "ici")}


def refitting(model, name, risk, data, times, cause, own):
    """A function(data) that makes the stored call of a model again on a training set. It is used only when, on the evaluation data, it gives back the predictions
    of the model itself; arguments with one value for every row cannot follow the training sets and are refused."""
    def why(text):
        raise InvalidInputError(f"validation: {name} cannot be refitted from its stored call ({text}); give fit = function(data), which fits the model to a training set and "
                                "returns it") from None
    fn, formula, args = model._call
    n = n_rows(data)
    for a, v in args.items():
        if n > 1 and v is not None and not isinstance(v, (str, dict)) and (len(v) if hasattr(v, "__len__") else 1) == n:
            why(f"the argument {a} = has one value for every row")

    def again(d):
        return fn(formula, d, **args)
    try:
        r = risk_of(again(data), data, times, cause, n, name, own)
    except Exception as e:
        why(e)
    gap = _core.reduce(_core.MAXABS, _ew.ew(_ew.SUB, r.reshape(-1), risk.reshape(-1)))
    if not np.isfinite(gap) or gap > 1e-8:
        why("fitted again on data it does not give back the predictions of the model: the data differ from those of the fit, or the fit cannot be repeated, for example a "
            "random method without a seed")
    return again


def _statistics(which, time, c, risk, times, cause, weights, cluster, score, how):
    """The extra statistics of one set of risks: name -> values; a statistic that cannot be computed is missing."""
    nt, out = len(times), {}

    def safe(f, size):
        try:
            return np.asarray(f(), dtype=np.float64).reshape(-1)
        except SurvXError:
            return np.full(size, np.nan)
    if "slope" in which and "binary" in how:
        out["slope"] = safe(lambda: how["binary"]["slope"](c, risk[:, 0], weights, cluster), 1)
    elif "slope" in which:
        out["slope"] = np.array([_evaluate.slope(time, c, np.ascontiguousarray(risk[:, j]), cause, how["zq"], weights, cluster)[0] for j in range(nt)])
    if "d" in which:
        out["d"] = safe(lambda: _evaluate.dstat(time, c, score, how["level"])[[0, 4]], 2)
    if "cindex" in which:
        out["cindex"] = safe(lambda: cindex(score, time, c, cause=cause, method=how["method"], tau=how["tau"], level=how["level"], weights=weights, cluster=cluster,
                                            tied_censoring=how["tied"]).concordance, 1)
    if "threshold" in which:
        out["threshold"] = safe(lambda: [_evaluate.at_cutoffs(time, c, risk[:, j], times[j], cause, None, weights, how["cutoffs"]) for j in range(nt)], 4 * nt * len(how["cutoffs"]))
    return out


def _extra_columns(cols, apparent, validated, nt):
    for k, v in apparent.items():
        if k != "threshold":
            for i, name in enumerate({"d": ("d", "r2_d")}.get(k, (k,))):
                pick = (lambda a: a) if k == "slope" else (lambda a, i=i: np.repeat(a[i], nt))
                cols[name], cols[name + "_validated"] = pick(v), pick(validated[k])


def _threshold_table(name, times, cutoffs, apparent, validated):
    nt, nq = len(times), len(cutoffs)
    a, v = (x.reshape(nt * nq, 4) for x in (apparent, validated))
    out = {"source": np.repeat(np.array([name], dtype=object), nt * nq), "time": np.repeat(times, nq), "cutoff": np.tile(cutoffs, nt)}
    for s, k in enumerate(_evaluate.CURVE):
        out[k], out[k + "_validated"] = a[:, s], v[:, s]
    return out


def _joined(parts):
    return Table({k: np.concatenate([p[k] for p in parts]) for k in parts[0]}) if parts else None


def validate(fits, inputs, risks, own, scores, data, time, c, times, cause, method, folds, B, seed, groups, level, weights, cluster, which, how):
    """The apparent and the validated measures of every source: table, method, info, notes and the values at the cutoffs."""
    n, nt, notes, parts, at_cutoffs = len(time), len(times), [], [], []
    binary = how.get("binary")                                # the outcome of assess(outcome=...): predictions without a time, and a logistic calibration curve

    def predicted(model, d, size, name):
        return risk_of(model, d, times, cause, size, name, own[name]) if binary is None else binary["risk"](model, d, size, name)
    who = "subjects" if cluster is None else "clusters"
    units = [np.array([i]) for i in range(n)]
    if cluster is not None:                                   # in the order in which they appear in the data
        code, G = codes_of(cluster)
        units = [np.flatnonzero(code == g) for g in range(G)]
    nu = len(units)
    if method == "cv":
        if folds < 2:
            raise InvalidInputError("folds must be a whole number >= 2")
        if nu < folds:
            raise InvalidInputError(f"fewer {who} ({nu}) than folds ({folds})")
        fold_of = np.zeros(nu, dtype=np.int32)
        check(lib.sc_stratified_folds(nu, codes_of(c)[0] if cluster is None else np.zeros(nu, dtype=np.int32), folds, seed, fold_of), "folds")
        fold = np.empty(n, dtype=np.int32)
        for u, f in zip(units, fold_of):
            fold[u] = f
    else:
        if B < 10:
            raise InvalidInputError("B must be a whole number >= 10")
        draws = _core.resample(nu, B, seed)
    wanted = [k for k in ("brier", "auc", "calibration") if k in which]
    names = [v for k in wanted for v in COLUMNS[k]]

    def measured(tm, st, r, w, cl, mask=7):
        A = (_evaluate.measures(tm, st, [r], times, cause, groups, level, None, mask, w, cl) if binary is None else binary["measures"](st, [r], groups, level, mask, w, cl))[0][0]
        return {k: A[:, _evaluate.COL[k]] for k in ("brier", "ipa", "auc", "oe", "ici")}

    def one(v, i):
        return None if v is None else v[i]
    for name, x in inputs.items():
        fit = fits.get(name)
        if fit is None:
            notes.append(f"{name}: no fit function was given for this source, it is not validated")
            continue
        risk, given, extra = risks[name], scores[name], [k for k in which if k in EXTRA]
        if given is not None and not callable(given) and set(RANKED) & set(extra):
            notes.append(f"{name}: a score given as numbers cannot be recomputed for the refitted models, D and the concordance index are not validated for it")
            extra = [k for k in extra if k not in RANKED]
        ranked = bool(set(RANKED) & set(extra))

        def index(model, d, r):
            """The score of a model for some subjects; the risk at the first time when it has none."""
            if not ranked:
                return None
            try:
                v = score_of(model, given, d, cause, len(r))[0]
            except Exception:
                v = None
            return np.ascontiguousarray(r[:, 0]) if v is None else v
        app = measured(time, c, risk, weights, cluster)
        xapp = _statistics(extra, time, c, risk, times, cause, weights, cluster, index(x, data, risk), how)
        cols, failed = {"source": np.repeat(np.array([name], dtype=object), nt), "time": times}, 0
        if method == "cv":
            pooled, score = np.full((n, nt), np.nan), np.full(n, np.nan)
            for f in range(1, folds + 1):
                test = np.flatnonzero(fold == f)
                try:
                    model, d = fit(rows_of(data, np.flatnonzero(fold != f))), rows_of(data, test)
                    r = predicted(model, d, len(test), name)
                    if ranked:
                        score[test] = index(model, d, r)
                    pooled[test] = r
                except Exception as e:
                    failed += 1
                    notes.append(f"{name}, fold {f}: {e}")
            if failed:
                notes.append(f"{name}: {failed} of {folds} folds failed, the cross-validated measures are missing")
                val, xval = {k: np.full(nt, np.nan) for k in app}, {k: np.full(len(v), np.nan) for k, v in xapp.items()}
            else:
                val, xval = measured(time, c, pooled, weights, cluster), _statistics(extra, time, c, pooled, times, cause, weights, cluster, score if ranked else None, how)
            for k in names:
                cols[k], cols[k + "_validated"] = app[k], val[k]
        else:
            used = ("brier", "ipa", "auc") + (("oe", "ici") if "calibration" in which else ())
            size, cut = sum(map(len, xapp.values())), list(accumulate(map(len, xapp.values())))[:-1]
            gain = np.full((B, len(used) * nt + size), np.nan)                          # the optimism of every number in every replicate
            for b in range(B):
                i = np.concatenate([units[u] for u in draws[b]])
                try:
                    d = rows_of(data, i)
                    model = fit(d)
                    inside, outside = predicted(model, d, len(i), name), predicted(model, data, n, name)
                    mask = 7 if "calibration" in which else 3
                    ab, ao = measured(time[i], c[i], inside, one(weights, i), None, mask), measured(time, c, outside, weights, None, mask)
                    xb = _statistics(extra, time[i], c[i], inside, times, cause, one(weights, i), None, index(model, d, inside), how)
                    xo = _statistics(extra, time, c, outside, times, cause, weights, None, index(model, data, outside), how)
                    gain[b] = _ew.ew(_ew.SUB, np.concatenate([*(ab[k] for k in used), *xb.values()]), np.concatenate([*(ao[k] for k in used), *xo.values()]))
                except Exception:                              # a replicate whose model cannot be fitted is counted and left out
                    failed += 1
            if failed:
                notes.append(f"{name}: {failed} of {B} bootstrap replicates failed and were left out")
            # every number is corrected by the mean of the replicates in which it is defined (a predictive value is not when nobody is on its side of
            # the cutoff); with fewer than half of them it is missing
            there = ~np.isnan(gain)
            few = np.count_nonzero(there, axis=0)
            mean = np.array([_core.reduce(_core.MEAN, np.ascontiguousarray(v[k])) if 2 * m >= B else np.nan for v, k, m in zip(gain.T, there.T, few)])
            if (2 * few < B).any():
                notes.append(f"{name}: corrected values are missing where fewer than half of the {B} bootstrap replicates gave a value (the fewest: {few.min()})")
            less = {k: mean[j * nt:(j + 1) * nt] for j, k in enumerate(used)}
            for k in [v for v in names if v not in ("oe", "ici")]:
                cols[k], cols[k + "_validated"] = app[k], _ew.ew(_ew.SUB, app[k], less[k])
            for k in ("brier", "auc"):
                if k in which:
                    cols["optimism_" + k] = less[k]
            for k in [v for v in names if v in ("oe", "ici")]:
                cols[k], cols[k + "_validated"] = app[k], _ew.ew(_ew.SUB, app[k], less[k])
            xval = {}
            if size:
                right = np.asarray(_ew.ew(_ew.SUB, np.concatenate(list(xapp.values())), mean[len(used) * nt:]))
                xval = dict(zip(xapp, np.split(right, cut)))
        _extra_columns(cols, xapp, xval, nt)
        if "threshold" in extra:
            at_cutoffs.append(_threshold_table(name, times, how["cutoffs"], xapp["threshold"], xval["threshold"]))
        parts.append(cols)
    if method == "cv":
        info = (f"{folds}-fold cross-validation: the model is refitted on the other folds, the risks of every subject come from the fold that left it out, and the pooled "
                "out-of-fold risks are scored with the same measures (Hastie et al. 2009, sec. 7.10)")
    else:
        info = (f"optimism-corrected bootstrap, {B} replicates: the model is refitted in each bootstrap sample and scored there and on the original data; the average difference "
                "(the optimism) is subtracted from the apparent value (Efron 1983; Harrell et al. 1996)")
        if binary is None:
            notes.append("bootstrap validation: no published study validates the optimism correction for the censoring-weighted Brier score and AUC, with or without competing risks "
                         "(Gerds and Schumacher 2007 treat the Brier score without competing risks with a different bootstrap estimator); it is offered as the standard correction applied "
                         "to these measures, and the censoring weights are re-estimated (Kaplan-Meier) in every sample")
    notes.append("the intervals of the apparent table do not apply to the validated values; the validation refits the model, which is the part the user function fit = defines")
    if cluster is not None:
        notes.append("whole clusters are kept together in the folds and resampled in the bootstrap")
    if set(which) & set(EXTRA) and binary is None:
        notes.append(f"validated {', '.join(k for k in which if k in EXTRA)}: the same estimators as the apparent values, scored on the pooled out-of-fold risks or corrected for the "
                     "bootstrap optimism; D and the concordance index use the linear predictor of the refitted model (the risk at the first time when it has none); the correction of "
                     "a rank-based index is offered without a published study of it for censored data")
    # sources without a value of a column cannot occur beside others: a score given as numbers leaves out D and the concordance index of that source only
    columns = list(dict.fromkeys(k for p in parts for k in p))
    parts = [{k: p.get(k, np.full(nt, np.nan)) for k in columns} for p in parts]
    return {"table": _joined(parts), "method": method, "info": info, "notes": notes, "threshold": _joined(at_cutoffs)}
